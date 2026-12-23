function result = runupStudy(p)
%RUNUPSTUDY Spin the levitated rotor from rest to full speed at constant acceleration with its balance
%   grade's unbalance, sensor noise and runout, and judge the largest measured displacement at the
%   sensors against ISO 14839-2 zone A, zoneALimit times the backup clearance. The linear synchronous
%   response is computed alongside, per unit balance grade, for the balance grades the bearing can carry.
q = amb.model.rotorProperties(p);
[state, controller] = amb.sim.levitatedState(q, p);
maxSpin = q.maxSpeed_radps;
scenario = struct('duration_s', p.sim.runupDuration_s, 'state', state, 'controller', controller, 'spin_radps', 0, ...
    'spinRate_radps2', maxSpin / p.sim.runupDuration_s, 'noise', true, 'load', [], 'injection', [], 'recordEvery', 1, 'voltageLimited', true);
out = amb.sim.simulate(p, scenario);
result.zoneA_m = p.iso.zoneALimit * p.backup.clearance_m;
rpm = out.spin_radps * 30 / pi;
measured = [hypot(out.measured_m(:, 1), out.measured_m(:, 2)), hypot(out.measured_m(:, 3), out.measured_m(:, 4))];
truth = [hypot(out.sensor_m(:, 1), out.sensor_m(:, 2)), hypot(out.sensor_m(:, 3), out.sensor_m(:, 4))];
binEdges = 0:500:p.speed.max_rpm;
result.binRpm = binEdges(1:end - 1) + 250;
result.binMeasured_m = zeros(numel(result.binRpm), 2);
result.binTrue_m = zeros(numel(result.binRpm), 2);
result.binCurrent_A = zeros(numel(result.binRpm), 1);
result.binVoltage_V = zeros(numel(result.binRpm), 1);
for b = 1:numel(result.binRpm)
    in = rpm >= binEdges(b) & rpm < binEdges(b + 1);
    result.binMeasured_m(b, :) = max(measured(in, :), [], 1);
    result.binTrue_m(b, :) = max(truth(in, :), [], 1);
    result.binCurrent_A(b) = max(max(abs(out.reference_A(in, :) - out.reference_A(1, :))));
    result.binVoltage_V(b) = max(max(abs(out.voltage_V(in, :))));
end
result.maxMeasured_m = max(measured(:));
result.maxTrue_m = max(truth(:));
result.shareOfZoneA = result.maxMeasured_m / result.zoneA_m;
result.contact = any(out.contact);
result.peakVoltage_V = out.peakVoltage_V;
result.voltageSaturatedShare = mean(out.voltageSaturated);
result.peakCurrentSwing_A = max(result.binCurrent_A);

response = amb.analysis.unbalanceResponse(p.speed.campbell_rpm, q, p);
perGrade = q.mass / maxSpin;
result.linear.rpm = response.rpm;
result.linear.sensorPerGrade = response.sensor * perGrade;
result.linear.bearingPerGrade = response.bearing * perGrade;
result.linear.currentPerGrade = response.current * perGrade;
result.linear.voltagePerGrade = response.voltage * perGrade;
grade = p.unbalance.grade_mps;
orbit = orbitRadius(response.sensor * perGrade * grade);
result.linear.orbit_m = orbit;
[result.linear.maxOrbit_m, k] = max(max(orbit, [], 2));
result.linear.maxOrbitRpm = response.rpm(k);
perGradeOrbit = max(max(orbitRadius(response.sensor * perGrade)));
perGradeCurrent = max(max(abs(response.current * perGrade)));
perGradeVoltage = max(max(abs(response.voltage * perGrade)));
result.gradeLimit.zoneA_mps = result.zoneA_m / perGradeOrbit;
result.gradeLimit.current_mps = (p.amplifier.maxCurrent_A - p.bearing.biasCurrent_A - max(abs(state(10:2:12)))) / perGradeCurrent;
result.gradeLimit.voltage_mps = (p.amplifier.maxVoltage_V - p.coil.resistance_ohm * max(abs(state(10:2:12)))) / perGradeVoltage;
result.time_s = out.time_s(1:20:end);
result.rpmTrace = rpm(1:20:end);
end

function radius = orbitRadius(amplitudes)
% Largest radius of each bearing's elliptical orbit x = real(X e^{iwt}), y = real(Y e^{iwt}).
radius = zeros(size(amplitudes, 1), 2);
for b = 1:2
    X = amplitudes(:, 2 * b - 1);
    Y = amplitudes(:, 2 * b);
    forward = abs(X - 1i * Y) / 2;
    backward = abs(X + 1i * Y) / 2;
    radius(:, b) = forward + backward;
end
end
