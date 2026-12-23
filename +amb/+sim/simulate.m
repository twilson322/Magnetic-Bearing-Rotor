function out = simulate(parameters, scenario)
%SIMULATE Nonlinear simulation of the rotor on its magnetic bearings under the digital controller.
%   The plant (rigid rotor, nonlinear magnets, coils, amplifier voltage limit, eddy lag, backup
%   bearings) is integrated with fixed-step RK4. The controller samples the sensors at
%   control.rate_Hz, with noise and once-per-revolution runout when scenario.noise is true, and its
%   output is clipped to the coils' current range, held, and applied delaySamples samples later. The
%   integrator stops while the output is clipped in the direction it would grow. scenario fields:
%   duration_s, state (16x1), controller (from levitatedState, or [] to start from the sensor
%   reading with empty integrators), spin_radps and spinRate_radps2 (spin is spin_radps +
%   spinRate_radps2*t), noise, load (struct with time_s and generalized (4x1), or []), injection
%   (struct with channel, amplitude_A and frequency_Hz added to the controller output, or []),
%   recordEvery (samples), and optionally voltageLimited (default true).
rotor = amb.model.rotorProperties(parameters);
controllerTerms = amb.control.controllerTerms(parameters);
step = parameters.sim.step_s;
stepsPerSample = round(controllerTerms.period / step);
samples = round(scenario.duration_s / controllerTerms.period);
state = scenario.state;
y = rotor.toSensors * state(1:4);
if isempty(scenario.controller)
    integrator = zeros(4, 1);
    filter = y;
    buffer = zeros(4, max(controllerTerms.delaySamples, 1));
else
    integrator = scenario.controller.integrator;
    filter = scenario.controller.filter;
    buffer = scenario.controller.buffer;
end
runoutPhase = [0; 0; 0.7; 0.7];
noise = zeros(4, samples);
if scenario.noise
    noise = reshape(gaussianSequence(parameters.sim.seed, 4 * samples), 4, samples);
end
options.voltageLimited = ~isfield(scenario, 'voltageLimited') || scenario.voltageLimited;
options.extraForce = zeros(4, 1);
every = scenario.recordEvery;
count = floor(samples / every);
out.time_s = zeros(count, 1);
out.spin_radps = zeros(count, 1);
out.bearing_m = zeros(count, 4);
out.sensor_m = zeros(count, 4);
out.measured_m = zeros(count, 4);
out.current_A = zeros(count, 4);
out.reference_A = zeros(count, 4);
out.voltage_V = zeros(count, 4);
out.contact = false(count, 1);
out.peakVoltage_V = 0;
out.voltageSaturated = false(samples, 1);
out.output_A = zeros(samples, 4);
out.injected_A = zeros(samples, 1);
recorded = 0;
lastContact = -inf;
contactSinceRecord = false;
for k = 0:samples - 1
    time = k * controllerTerms.period;
    spinAngle = scenario.spin_radps * time + scenario.spinRate_radps2 * time^2 / 2;
    y = rotor.toSensors * state(1:4);
    measured = y;
    if scenario.noise
        measured = measured + parameters.sensor.noise_m * noise(:, k + 1) + ...
            parameters.sensor.runout_m * [cos(spinAngle + runoutPhase(1));
            sin(spinAngle + runoutPhase(2));
            cos(spinAngle + runoutPhase(3));
            sin(spinAngle + runoutPhase(4))];
    end
    candidate = integrator + controllerTerms.period * measured;
    unclipped = -(controllerTerms.proportional * measured + ...
        controllerTerms.integral * candidate + ...
        controllerTerms.derivative * controllerTerms.filterGain * (measured - filter));
    command = min(max(unclipped, -controllerTerms.maxCurrent), controllerTerms.maxCurrent);
    holdIntegrator = command ~= unclipped & ...
        sign(-controllerTerms.integral * controllerTerms.period * measured) == sign(unclipped);
    integrator(~holdIntegrator) = candidate(~holdIntegrator);
    filter = filter + controllerTerms.filterStep * (measured - filter);
    injected = 0;
    if ~isempty(scenario.injection)
        injected = scenario.injection.amplitude_A * ...
            sin(2 * pi * scenario.injection.frequency_Hz * time);
        command(scenario.injection.channel) = command(scenario.injection.channel) + injected;
    end
    out.output_A(k + 1, :) = command.';
    out.injected_A(k + 1) = injected;
    if controllerTerms.delaySamples == 0
        reference = command;
    else
        reference = buffer(:, end);
        buffer = [command, buffer(:, 1:end - 1)];
    end
    if ~isempty(scenario.load) && time >= scenario.load.time_s
        options.extraForce = scenario.load.generalized;
    end
    contact = false;
    saturated = false;
    rate = scenario.spinRate_radps2;
    for substep = 1:stepsPerSample
        stepStart = time + (substep - 1) * step;
        stepMiddle = stepStart + step / 2;
        stepEnd = stepStart + step;
        [k1, outputs] = amb.model.plantDerivative(state, reference, ...
            scenario.spin_radps + rate * stepStart, rate, ...
            scenario.spin_radps * stepStart + rate * stepStart^2 / 2, rotor, parameters, options);
        k2 = amb.model.plantDerivative(state + step / 2 * k1, reference, ...
            scenario.spin_radps + rate * stepMiddle, rate, ...
            scenario.spin_radps * stepMiddle + rate * stepMiddle^2 / 2, rotor, parameters, options);
        k3 = amb.model.plantDerivative(state + step / 2 * k2, reference, ...
            scenario.spin_radps + rate * stepMiddle, rate, ...
            scenario.spin_radps * stepMiddle + rate * stepMiddle^2 / 2, rotor, parameters, options);
        k4 = amb.model.plantDerivative(state + step * k3, reference, ...
            scenario.spin_radps + rate * stepEnd, rate, ...
            scenario.spin_radps * stepEnd + rate * stepEnd^2 / 2, rotor, parameters, options);
        state = state + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
        contact = contact || outputs.contact;
        saturated = saturated || any(abs(outputs.voltage) >= parameters.amplifier.maxVoltage_V);
        out.peakVoltage_V = max(out.peakVoltage_V, max(abs(outputs.voltage)));
    end
    out.voltageSaturated(k + 1) = saturated;
    if contact
        lastContact = time;
    end
    contactSinceRecord = contactSinceRecord || contact;
    if mod(k, every) == 0 && recorded < count
        recorded = recorded + 1;
        out.time_s(recorded) = time;
        out.spin_radps(recorded) = scenario.spin_radps + scenario.spinRate_radps2 * time;
        out.bearing_m(recorded, :) = (rotor.toBearings * state(1:4)).';
        out.sensor_m(recorded, :) = y.';
        out.measured_m(recorded, :) = measured.';
        out.current_A(recorded, :) = state(9:12).';
        out.reference_A(recorded, :) = reference.';
        out.voltage_V(recorded, :) = outputs.voltage.';
        out.contact(recorded) = contactSinceRecord;
        contactSinceRecord = false;
    end
end
out.lastContact_s = lastContact;
out.anyContact = lastContact >= 0;
out.finalState = state;

end

function values = gaussianSequence(seed, count)
% Park-Miller generator with Box-Muller, so runs repeat exactly in every MATLAB release.
values = zeros(count, 1);
x = mod(seed, 2147483646) + 1;
for n = 1:count
    x = mod(16807 * x, 2147483647);
    firstUniform = x / 2147483647;
    x = mod(16807 * x, 2147483647);
    secondUniform = x / 2147483647;
    values(n) = sqrt(-2 * log(firstUniform)) * cos(2 * pi * secondUniform);
end
end
