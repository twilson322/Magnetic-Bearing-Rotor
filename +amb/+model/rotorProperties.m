function rotor = rotorProperties(parameters)
%ROTORPROPERTIES Rigid-rotor mass properties, bearing and sensor offsets from the center of mass,
%   the magnets' force constant, the matrices that map the rotor's coordinates to bearings and
%   sensors, and the operating point where the magnets carry the weight at the bearing centers.
%   Coordinates are r = [x; y; slopeX; slopeY] of the center of mass, where slopeX = dx/dz and
%   slopeY = dy/dz, so a point at axial offset s moves by [x + s*slopeX; y + s*slopeY].
radius = parameters.shaft.diameter_m / 2;
shaftMass = parameters.shaft.density_kgpm3 * pi * radius^2 * parameters.shaft.length_m;
masses = [shaftMass; parameters.disks.table(:, 1)];
positions = [parameters.shaft.length_m / 2; parameters.disks.table(:, 4)];
ownTransverse = [shaftMass * (3 * radius^2 + parameters.shaft.length_m^2) / 12;
    parameters.disks.table(:, 3)];
polar = [shaftMass * radius^2 / 2; parameters.disks.table(:, 2)];
rotor.mass = sum(masses);
rotor.center_m = sum(masses .* positions) / rotor.mass;
rotor.transverseInertia = sum(ownTransverse + masses .* (positions - rotor.center_m).^2);
rotor.polarInertia = sum(polar);
rotor.bearingOffset = parameters.bearing.position_m - rotor.center_m;
rotor.sensorOffset = parameters.sensor.position_m - rotor.center_m;
rotor.unbalanceOffset = parameters.unbalance.position_m - rotor.center_m;
rotor.toBearings = pointMap(rotor.bearingOffset);
rotor.toSensors = pointMap(rotor.sensorOffset);
rotor.toUnbalance = pointMap(rotor.unbalanceOffset);
rotor.massMatrix = diag([rotor.mass, rotor.mass, rotor.transverseInertia, rotor.transverseInertia]);
% Spin couples the slopes: I_t*slopeX'' + I_p*spin*slopeY' = Mx and I_t*slopeY'' - I_p*spin*slopeX'
% = My.
rotor.gyroscopic = [zeros(2, 4); 0, 0, 0, rotor.polarInertia; 0, 0, -rotor.polarInertia, 0];
% Differential magnet pair: F = k*((biasCurrent + i)^2/(airGap - u)^2 - (biasCurrent - i)^2/(airGap
% + u)^2), with k set so the force-current gain at the center equals the parameter. The negative
% stiffness follows from it.
airGap = parameters.bearing.airGap_m;
biasCurrent = parameters.bearing.biasCurrent_A;
rotor.magnetConstant = parameters.bearing.forceCurrentGain_NpA * airGap^2 / (4 * biasCurrent);
rotor.forceCurrentGain = parameters.bearing.forceCurrentGain_NpA;
rotor.negativeStiffness = 4 * rotor.magnetConstant * biasCurrent^2 / airGap^3;
% At the centers the force is exactly forceCurrentGain times the control current, so the weight sets
% the vertical control currents. The negative stiffness grows with the square of the control
% current.
weight = [0; rotor.mass * parameters.gravity_mps2; 0; 0];
rotor.operatingCurrent = zeros(4, 1);
rotor.operatingCurrent([2, 4]) = rotor.toBearings([2, 4], [2, 4])' \ weight([2, 4]) / ...
    rotor.forceCurrentGain;
rotor.channelStiffness = rotor.negativeStiffness * (1 + (rotor.operatingCurrent / biasCurrent).^2);
rotor.maxSpeed_radps = parameters.speed.max_rpm * pi / 30;
rotor.unbalance_kgm = rotor.mass * parameters.unbalance.grade_mps / rotor.maxSpeed_radps;
rotor.amplifierGain = parameters.coil.inductance_H * 2 * pi * ...
    parameters.amplifier.currentBandwidth_Hz;
end

function T = pointMap(offsets)
T = [1, 0, offsets(1), 0; 0, 1, 0, offsets(1)];
if numel(offsets) > 1
    T = [T; 1, 0, offsets(2), 0; 0, 1, 0, offsets(2)];
end
end
