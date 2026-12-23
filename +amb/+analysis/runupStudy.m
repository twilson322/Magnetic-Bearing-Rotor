function result = runupStudy(parameters)
%RUNUPSTUDY Spin the levitated rotor from rest to full speed at constant acceleration with its
%   balance grade's unbalance, sensor noise and runout, and judge the largest measured displacement
%   at the sensors against ISO 14839-2 zone A, zoneALimit times the backup clearance. The linear
%   synchronous response is computed alongside, per unit balance grade, for the balance grades the
%   bearing can carry.
rotor = amb.model.rotorProperties(parameters);
[state, controller] = amb.sim.levitatedState(rotor, parameters);
maxSpin = rotor.maxSpeed_radps;
scenario = struct('duration_s', parameters.sim.runupDuration_s, 'state', state, 'controller', ...
    controller, 'spin_radps', 0, ...
    'spinRate_radps2', maxSpin / parameters.sim.runupDuration_s, 'noise', true, 'load', [], ...
        'injection', [], 'recordEvery', 1, 'voltageLimited', true);
out = amb.sim.simulate(parameters, scenario);
result.zoneA_m = parameters.iso.zoneALimit * parameters.backup.clearance_m;
rpm = out.spin_radps * 30 / pi;
measured = [hypot(out.measured_m(:, 1), out.measured_m(:, 2)), ...
    hypot(out.measured_m(:, 3), out.measured_m(:, 4))];
truth = [hypot(out.sensor_m(:, 1), out.sensor_m(:, 2)), ...
    hypot(out.sensor_m(:, 3), out.sensor_m(:, 4))];
binEdges = 0:500:parameters.speed.max_rpm;
result.binRpm = binEdges(1:end - 1) + 250;
result.binMeasured_m = zeros(numel(result.binRpm), 2);
result.binTrue_m = zeros(numel(result.binRpm), 2);
result.binCurrent_A = zeros(numel(result.binRpm), 1);
result.binVoltage_V = zeros(numel(result.binRpm), 1);
for binRpmIndex = 1:numel(result.binRpm)
    inBin = rpm >= binEdges(binRpmIndex) & rpm < binEdges(binRpmIndex + 1);
    result.binMeasured_m(binRpmIndex, :) = max(measured(inBin, :), [], 1);
    result.binTrue_m(binRpmIndex, :) = max(truth(inBin, :), [], 1);
    result.binCurrent_A(binRpmIndex) = ...
        max(max(abs(out.reference_A(inBin, :) - out.reference_A(1, :))));
    result.binVoltage_V(binRpmIndex) = max(max(abs(out.voltage_V(inBin, :))));
end
result.maxMeasured_m = max(measured(:));
result.maxTrue_m = max(truth(:));
result.shareOfZoneA = result.maxMeasured_m / result.zoneA_m;
result.contact = any(out.contact);
result.peakVoltage_V = out.peakVoltage_V;
result.voltageSaturatedShare = mean(out.voltageSaturated);
result.peakCurrentSwing_A = max(result.binCurrent_A);

response = amb.analysis.unbalanceResponse(parameters.speed.campbell_rpm, rotor, parameters);
perGrade = rotor.mass / maxSpin;
result.linear.rpm = response.rpm;
result.linear.sensorPerGrade = response.sensor * perGrade;
result.linear.bearingPerGrade = response.bearing * perGrade;
result.linear.currentPerGrade = response.current * perGrade;
result.linear.voltagePerGrade = response.voltage * perGrade;
grade = parameters.unbalance.grade_mps;
orbit = orbitRadius(response.sensor * perGrade * grade);
result.linear.orbit_m = orbit;
[result.linear.maxOrbit_m, worst] = max(max(orbit, [], 2));
result.linear.maxOrbitRpm = response.rpm(worst);
perGradeOrbit = max(max(orbitRadius(response.sensor * perGrade)));
perGradeCurrent = max(max(abs(response.current * perGrade)));
perGradeVoltage = max(max(abs(response.voltage * perGrade)));
result.gradeLimit.zoneA_mps = result.zoneA_m / perGradeOrbit;
result.gradeLimit.current_mps = (parameters.amplifier.maxCurrent_A - ...
    parameters.bearing.biasCurrent_A - max(abs(state(10:2:12)))) / perGradeCurrent;
result.gradeLimit.voltage_mps = (parameters.amplifier.maxVoltage_V - ...
    parameters.coil.resistance_ohm * max(abs(state(10:2:12)))) / perGradeVoltage;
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
