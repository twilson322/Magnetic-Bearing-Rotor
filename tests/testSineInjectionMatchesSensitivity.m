function testSineInjectionMatchesSensitivity()
% The way a magnetic bearing is commissioned: add a sine to one channel's controller output in the
% nonlinear simulation and divide it into that channel's total output. The ratio must match the
% computed sensitivity near its peak.
parameters = amb.defaultParameters();
rotor = amb.model.rotorProperties(parameters);
[state, controller] = amb.sim.levitatedState(rotor, parameters);
frequency = 80;
channel = 4;
scenario = struct('duration_s', 0.3, 'state', state, 'controller', controller, 'spin_radps', 0, ...
    'spinRate_radps2', 0, ...
    'noise', false, 'load', [], 'injection', ...
        struct('channel', channel, 'amplitude_A', 0.05, 'frequency_Hz', frequency), ...
        'recordEvery', 10);
out = amb.sim.simulate(parameters, scenario);
period = 1 / parameters.control.rate_Hz;
window = round(0.2 / period);
time = (numel(out.injected_A) - window:numel(out.injected_A) - 1)' * period;
total = out.output_A(end - window + 1:end, channel) - ...
    mean(out.output_A(end - window + 1:end, channel));
injected = out.injected_A(end - window + 1:end);
basis = exp(-2i * pi * frequency * time);
measured = abs(sum(total .* basis)) / abs(sum(injected .* basis));
computed = amb.control.loopSensitivity(0, rotor, parameters, frequency);
assert(abs(measured - computed.magnitude(channel)) / computed.magnitude(channel) < 0.005, ...
    'measured %.4f, computed %.4f', measured, computed.magnitude(channel));
end
