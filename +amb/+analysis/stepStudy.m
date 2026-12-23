function result = stepStudy(parameters)
%STEPSTUDY The largest sudden downward load at the impeller that the levitated rotor rejects without
%   touching its backup bearings and while settling back within settleBand_m, found by bisection,
%   with the amplifier's voltage limit and without it. The static capacity, from the coils' current
%   limit alone, is computed alongside, and both are repeated for the first tuning
%   (study.firstTuning), with each tuning's sensitivity peak at standstill and the share of samples
%   in which sensor noise alone drives the amplifier to its voltage limit.
rotor = amb.model.rotorProperties(parameters);
[state, controller] = amb.sim.levitatedState(rotor, parameters);
result.limited_N = largestRejected(parameters, rotor, state, controller, true);
result.unlimited_N = largestRejected(parameters, rotor, state, controller, false);
[~, result.limitedResponse] = trial(parameters, rotor, state, controller, result.limited_N, true);
[~, result.failedResponse] = trial(parameters, rotor, state, controller, ...
    result.limited_N + 4 * parameters.study.stepTolerance_N, true);
[~, result.unlimitedSameLoad] = trial(parameters, rotor, state, controller, ...
    result.limited_N + 4 * parameters.study.stepTolerance_N, false);

% Static capacity: bearing forces that hold the weight and the load at the center, each at most the
% force of one coil at the current limit with the other off.
largestForce = rotor.magnetConstant * parameters.amplifier.maxCurrent_A^2 / ...
    parameters.bearing.airGap_m^2;
geometry = rotor.toBearings([2, 4], [2, 4])';
perNewton = geometry \ [1; rotor.unbalanceOffset];
weight = geometry \ [rotor.mass * parameters.gravity_mps2; 0];
limits = [(largestForce - weight) ./ perNewton; (-largestForce - weight) ./ perNewton];
result.static_N = min(limits(limits > 0));
result.largestBearingForce_N = largestForce;

first = parameters;
first.control.proportional_Apm = parameters.study.firstTuning.proportional_Apm;
first.control.derivative_Aspm = parameters.study.firstTuning.derivative_Aspm;
first.control.derivativeFilter_Hz = parameters.study.firstTuning.derivativeFilter_Hz;
[firstState, firstController] = amb.sim.levitatedState(rotor, first);
result.first.limited_N = largestRejected(first, rotor, firstState, firstController, true);
frequencies = logspace(0, log10(0.998 * parameters.control.rate_Hz / 2), 400);
current = amb.control.loopSensitivity(0, rotor, parameters, frequencies);
result.sensitivityPeak_dB = 20 * log10(current.peak);
earlier = amb.control.loopSensitivity(0, rotor, first, frequencies);
result.first.sensitivityPeak_dB = 20 * log10(earlier.peak);
result.noiseVoltageShare = noiseVoltageShare(parameters, rotor, state, controller);
result.first.noiseVoltageShare = noiseVoltageShare(first, rotor, firstState, firstController);
end

function share = noiseVoltageShare(parameters, rotor, state, controller)
scenario = struct('duration_s', parameters.study.noiseDuration_s, 'state', state, 'controller', ...
    controller, 'spin_radps', 0, ...
    'spinRate_radps2', 0, 'noise', true, 'load', [], 'injection', [], 'recordEvery', 50);
out = amb.sim.simulate(parameters, scenario);
share = mean(out.voltageSaturated);
end

function load = largestRejected(parameters, rotor, state, controller, voltageLimited)
low = 0;
high = parameters.study.stepSearchMax_N;
while high - low > parameters.study.stepTolerance_N
    middle = (low + high) / 2;
    if trial(parameters, rotor, state, controller, middle, voltageLimited)
        low = middle;
    else
        high = middle;
    end
end
load = low;
end

function [held, response] = trial(parameters, rotor, state, controller, force, voltageLimited)
generalized = rotor.toUnbalance' * [0; -force];
scenario = struct('duration_s', parameters.study.stepDuration_s, 'state', state, 'controller', ...
    controller, 'spin_radps', 0, ...
    'spinRate_radps2', 0, 'noise', false, 'load', ...
        struct('time_s', 0.01, 'generalized', generalized), 'injection', [], ...
    'recordEvery', 2, 'voltageLimited', voltageLimited);
out = amb.sim.simulate(parameters, scenario);
atBearings = rotor.toBearings * out.finalState(1:4);
final = max(hypot(atBearings([1, 3]), atBearings([2, 4])));
held = ~out.anyContact && final < parameters.study.settleBand_m;
response.load_N = force;
response.time_s = out.time_s;
response.bearing_m = out.bearing_m;
response.reference_A = out.reference_A;
response.voltage_V = out.voltage_V;
response.contact = out.contact;
end
