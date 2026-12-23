function result = stepStudy(p)
%STEPSTUDY The largest sudden downward load at the impeller that the levitated rotor rejects without
%   touching its backup bearings and while settling back within settleBand_m, found by bisection, with the
%   amplifier's voltage limit and without it. The static capacity, from the coils' current limit alone,
%   is computed alongside, and both are repeated for the first tuning (study.firstTuning), with each
%   tuning's sensitivity peak at standstill and the share of samples in which sensor noise alone drives the
%   amplifier to its voltage limit.
q = amb.model.rotorProperties(p);
[state, controller] = amb.sim.levitatedState(q, p);
result.limited_N = largestRejected(p, q, state, controller, true);
result.unlimited_N = largestRejected(p, q, state, controller, false);
[~, result.limitedResponse] = trial(p, q, state, controller, result.limited_N, true);
[~, result.failedResponse] = trial(p, q, state, controller, result.limited_N + 4 * p.study.stepTolerance_N, true);
[~, result.unlimitedSameLoad] = trial(p, q, state, controller, result.limited_N + 4 * p.study.stepTolerance_N, false);

% Static capacity: bearing forces that hold the weight and the load at the center, each at most the force
% of one coil at the current limit with the other off.
largestForce = q.magnetConstant * p.amplifier.maxCurrent_A^2 / p.bearing.airGap_m^2;
geometry = q.toBearings([2, 4], [2, 4])';
perNewton = geometry \ [1; q.unbalanceOffset];
weight = geometry \ [q.mass * p.gravity_mps2; 0];
limits = [(largestForce - weight) ./ perNewton; (-largestForce - weight) ./ perNewton];
result.static_N = min(limits(limits > 0));
result.largestBearingForce_N = largestForce;

first = p;
first.control.proportional_Apm = p.study.firstTuning.proportional_Apm;
first.control.derivative_Aspm = p.study.firstTuning.derivative_Aspm;
first.control.derivativeFilter_Hz = p.study.firstTuning.derivativeFilter_Hz;
[firstState, firstController] = amb.sim.levitatedState(q, first);
result.first.limited_N = largestRejected(first, q, firstState, firstController, true);
frequencies = logspace(0, log10(0.998 * p.control.rate_Hz / 2), 400);
current = amb.control.loopSensitivity(0, q, p, frequencies);
result.sensitivityPeak_dB = 20 * log10(current.peak);
earlier = amb.control.loopSensitivity(0, q, first, frequencies);
result.first.sensitivityPeak_dB = 20 * log10(earlier.peak);
result.noiseVoltageShare = noiseVoltageShare(p, q, state, controller);
result.first.noiseVoltageShare = noiseVoltageShare(first, q, firstState, firstController);
end

function share = noiseVoltageShare(p, q, state, controller)
scenario = struct('duration_s', p.study.noiseDuration_s, 'state', state, 'controller', controller, 'spin_radps', 0, ...
    'spinRate_radps2', 0, 'noise', true, 'load', [], 'injection', [], 'recordEvery', 50);
out = amb.sim.simulate(p, scenario);
share = mean(out.voltageSaturated);
end

function load = largestRejected(p, q, state, controller, voltageLimited)
low = 0;
high = p.study.stepSearchMax_N;
while high - low > p.study.stepTolerance_N
    middle = (low + high) / 2;
    if trial(p, q, state, controller, middle, voltageLimited)
        low = middle;
    else
        high = middle;
    end
end
load = low;
end

function [ok, response] = trial(p, q, state, controller, force, voltageLimited)
generalized = q.toUnbalance' * [0; -force];
scenario = struct('duration_s', p.study.stepDuration_s, 'state', state, 'controller', controller, 'spin_radps', 0, ...
    'spinRate_radps2', 0, 'noise', false, 'load', struct('time_s', 0.01, 'generalized', generalized), 'injection', [], ...
    'recordEvery', 2, 'voltageLimited', voltageLimited);
out = amb.sim.simulate(p, scenario);
atBearings = q.toBearings * out.finalState(1:4);
final = max(hypot(atBearings([1, 3]), atBearings([2, 4])));
ok = ~out.anyContact && final < p.study.settleBand_m;
response.load_N = force;
response.time_s = out.time_s;
response.bearing_m = out.bearing_m;
response.reference_A = out.reference_A;
response.voltage_V = out.voltage_V;
response.contact = out.contact;
end
