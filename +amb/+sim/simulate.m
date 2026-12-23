function out = simulate(p, scenario)
%SIMULATE Nonlinear simulation of the rotor on its magnetic bearings under the digital controller.
%   The plant (rigid rotor, nonlinear magnets, coils, amplifier voltage limit, eddy lag, backup bearings)
%   is integrated with fixed-step RK4. The controller samples the sensors at control.rate_Hz, with noise
%   and once-per-revolution runout when scenario.noise is true, and its output is clipped to the coils'
%   current range, held, and applied delaySamples samples later. The integrator stops while the output is
%   clipped in the direction it would grow.
%   scenario fields: duration_s, state (16x1), controller (from levitatedState, or [] to start from the
%   sensor reading with empty integrators), spin_radps and spinRate_radps2 (spin is
%   spin_radps + spinRate_radps2*t), noise, load (struct with time_s and generalized (4x1), or []),
%   injection (struct with channel, amplitude_A and frequency_Hz added to the controller output, or []),
%   recordEvery (samples), and optionally voltageLimited (default true).
q = amb.model.rotorProperties(p);
c = amb.control.controllerTerms(p);
h = p.sim.step_s;
stepsPerSample = round(c.period / h);
samples = round(scenario.duration_s / c.period);
state = scenario.state;
y = q.toSensors * state(1:4);
if isempty(scenario.controller)
    integrator = zeros(4, 1);
    filter = y;
    buffer = zeros(4, max(c.delaySamples, 1));
else
    integrator = scenario.controller.integrator;
    filter = scenario.controller.filter;
    buffer = scenario.controller.buffer;
end
runoutPhase = [0; 0; 0.7; 0.7];
noise = zeros(4, samples);
if scenario.noise
    noise = reshape(gaussianSequence(p.sim.seed, 4 * samples), 4, samples);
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
    t = k * c.period;
    spinAngle = scenario.spin_radps * t + scenario.spinRate_radps2 * t^2 / 2;
    y = q.toSensors * state(1:4);
    measured = y;
    if scenario.noise
        measured = measured + p.sensor.noise_m * noise(:, k + 1) + p.sensor.runout_m * [cos(spinAngle + runoutPhase(1)); sin(spinAngle + runoutPhase(2)); cos(spinAngle + runoutPhase(3)); sin(spinAngle + runoutPhase(4))];
    end
    candidate = integrator + c.period * measured;
    unclipped = -(c.proportional * measured + c.integral * candidate + c.derivative * c.filterGain * (measured - filter));
    command = min(max(unclipped, -c.maxCurrent), c.maxCurrent);
    holdIntegrator = command ~= unclipped & sign(-c.integral * c.period * measured) == sign(unclipped);
    integrator(~holdIntegrator) = candidate(~holdIntegrator);
    filter = filter + c.filterStep * (measured - filter);
    injected = 0;
    if ~isempty(scenario.injection)
        injected = scenario.injection.amplitude_A * sin(2 * pi * scenario.injection.frequency_Hz * t);
        command(scenario.injection.channel) = command(scenario.injection.channel) + injected;
    end
    out.output_A(k + 1, :) = command.';
    out.injected_A(k + 1) = injected;
    if c.delaySamples == 0
        reference = command;
    else
        reference = buffer(:, end);
        buffer = [command, buffer(:, 1:end - 1)];
    end
    if ~isempty(scenario.load) && t >= scenario.load.time_s
        options.extraForce = scenario.load.generalized;
    end
    contact = false;
    saturated = false;
    rate = scenario.spinRate_radps2;
    for j = 1:stepsPerSample
        tj = t + (j - 1) * h;
        tm = tj + h / 2;
        te = tj + h;
        [k1, o] = amb.model.plantDerivative(state, reference, scenario.spin_radps + rate * tj, rate, scenario.spin_radps * tj + rate * tj^2 / 2, q, p, options);
        k2 = amb.model.plantDerivative(state + h / 2 * k1, reference, scenario.spin_radps + rate * tm, rate, scenario.spin_radps * tm + rate * tm^2 / 2, q, p, options);
        k3 = amb.model.plantDerivative(state + h / 2 * k2, reference, scenario.spin_radps + rate * tm, rate, scenario.spin_radps * tm + rate * tm^2 / 2, q, p, options);
        k4 = amb.model.plantDerivative(state + h * k3, reference, scenario.spin_radps + rate * te, rate, scenario.spin_radps * te + rate * te^2 / 2, q, p, options);
        state = state + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
        contact = contact || o.contact;
        saturated = saturated || any(abs(o.voltage) >= p.amplifier.maxVoltage_V);
        out.peakVoltage_V = max(out.peakVoltage_V, max(abs(o.voltage)));
    end
    out.voltageSaturated(k + 1) = saturated;
    if contact
        lastContact = t;
    end
    contactSinceRecord = contactSinceRecord || contact;
    if mod(k, every) == 0 && recorded < count
        recorded = recorded + 1;
        out.time_s(recorded) = t;
        out.spin_radps(recorded) = scenario.spin_radps + scenario.spinRate_radps2 * t;
        out.bearing_m(recorded, :) = (q.toBearings * state(1:4)).';
        out.sensor_m(recorded, :) = y.';
        out.measured_m(recorded, :) = measured.';
        out.current_A(recorded, :) = state(9:12).';
        out.reference_A(recorded, :) = reference.';
        out.voltage_V(recorded, :) = o.voltage.';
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
    u1 = x / 2147483647;
    x = mod(16807 * x, 2147483647);
    u2 = x / 2147483647;
    values(n) = sqrt(-2 * log(u1)) * cos(2 * pi * u2);
end
end
