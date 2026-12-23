function testCancellationSettlesAtTheOptimum()
%TESTCANCELLATIONSETTLESATTHEOPTIMUM The synchronous current that the formula gives cannot be
%   improved by small changes, and the linear response it is built on matches the unbalance response
%   of the run-up.
parameters = amb.defaultParameters();
rotor = amb.flex.finiteElements(parameters);
designs = amb.flex.schedule(rotor, parameters);
spin = 24000 * pi / 30;
controller = amb.flex.scheduled(designs, spin);
best = amb.flex.unbalanceResponse(spin, controller, rotor, parameters, true);
plain = amb.flex.unbalanceResponse(spin, controller, rotor, parameters, false);
currentWeight = parameters.cancel.currentWeight_mpA;
cost = @(extra) norm(plain.sensor + best.sensitivity * extra)^2 + ...
    currentWeight^2 * norm(plain.command + best.currentMap * extra)^2;
randn('state', 2); %#ok<RAND>
for trial = 1:20
    nudge = 0.05 * norm(best.extra) * (randn(4, 1) + 1i * randn(4, 1));
    assert(cost(best.extra + nudge) > cost(best.extra), 'a nudged current did better');
end
quiet = parameters;
quiet.sensor.noise_m = 0;
quiet.sensor.runout_m = 0;
% The unbalance grade sets the eccentricity from the top speed, so the formula has to use the same
% one.
quiet.speed.max_rpm = 12500;
spin = 12000 * pi / 30;
plain = amb.flex.unbalanceResponse(spin, amb.flex.scheduled(designs, spin), rotor, quiet, false);
run = amb.flex.runup(designs, rotor, quiet, false);
near = abs(run.rpm - 12000) < 60;
% Longest half-axis of each end's orbit.
sensor = plain.sensor([1, 3]);
sensorParameters = plain.sensor([2, 4]);
expected = max((abs(sensor + 1i * sensorParameters) + abs(sensor - 1i * sensorParameters)) / 2);
assert(abs(max(run.sensorPeak_m(near)) / expected - 1) < 0.1, ...
    'the run-up shows %.2f um and the formula %.2f um', 1e6 * max(run.sensorPeak_m(near)), ...
    1e6 * expected);
end
