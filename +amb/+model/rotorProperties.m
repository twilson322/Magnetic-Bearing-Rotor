function q = rotorProperties(p)
%ROTORPROPERTIES Rigid-rotor mass properties, bearing and sensor offsets from the center of mass, the
%   magnets' force constant, the matrices that map the rotor's coordinates to bearings and sensors, and the
%   operating point where the magnets carry the weight at the bearing centers.
%   Coordinates are r = [x; y; slopeX; slopeY] of the center of mass, where slopeX = dx/dz and
%   slopeY = dy/dz, so a point at axial offset s moves by [x + s*slopeX; y + s*slopeY].
radius = p.shaft.diameter_m / 2;
shaftMass = p.shaft.density_kgpm3 * pi * radius^2 * p.shaft.length_m;
masses = [shaftMass; p.disks.table(:, 1)];
positions = [p.shaft.length_m / 2; p.disks.table(:, 4)];
ownTransverse = [shaftMass * (3 * radius^2 + p.shaft.length_m^2) / 12; p.disks.table(:, 3)];
polar = [shaftMass * radius^2 / 2; p.disks.table(:, 2)];
q.mass = sum(masses);
q.center_m = sum(masses .* positions) / q.mass;
q.transverseInertia = sum(ownTransverse + masses .* (positions - q.center_m).^2);
q.polarInertia = sum(polar);
q.bearingOffset = p.bearing.position_m - q.center_m;
q.sensorOffset = p.sensor.position_m - q.center_m;
q.unbalanceOffset = p.unbalance.position_m - q.center_m;
q.toBearings = pointMap(q.bearingOffset);
q.toSensors = pointMap(q.sensorOffset);
q.toUnbalance = pointMap(q.unbalanceOffset);
q.massMatrix = diag([q.mass, q.mass, q.transverseInertia, q.transverseInertia]);
% Spin couples the slopes: I_t*slopeX'' + I_p*spin*slopeY' = Mx and I_t*slopeY'' - I_p*spin*slopeX' = My.
q.gyroscopic = [zeros(2, 4); 0, 0, 0, q.polarInertia; 0, 0, -q.polarInertia, 0];
% Differential magnet pair: F = k*((i0 + i)^2/(g0 - u)^2 - (i0 - i)^2/(g0 + u)^2), with k set so the
% force-current gain at the center equals the parameter. The negative stiffness follows from it.
g0 = p.bearing.airGap_m;
i0 = p.bearing.biasCurrent_A;
q.magnetConstant = p.bearing.forceCurrentGain_NpA * g0^2 / (4 * i0);
q.forceCurrentGain = p.bearing.forceCurrentGain_NpA;
q.negativeStiffness = 4 * q.magnetConstant * i0^2 / g0^3;
% At the centers the force is exactly forceCurrentGain times the control current, so the weight sets the
% vertical control currents. The negative stiffness grows with the square of the control current.
weight = [0; q.mass * p.gravity_mps2; 0; 0];
q.operatingCurrent = zeros(4, 1);
q.operatingCurrent([2, 4]) = q.toBearings([2, 4], [2, 4])' \ weight([2, 4]) / q.forceCurrentGain;
q.channelStiffness = q.negativeStiffness * (1 + (q.operatingCurrent / i0).^2);
q.maxSpeed_radps = p.speed.max_rpm * pi / 30;
q.unbalance_kgm = q.mass * p.unbalance.grade_mps / q.maxSpeed_radps;
q.amplifierGain = p.coil.inductance_H * 2 * pi * p.amplifier.currentBandwidth_Hz;
end

function T = pointMap(offsets)
T = [1, 0, offsets(1), 0; 0, 1, 0, offsets(1)];
if numel(offsets) > 1
    T = [T; 1, 0, offsets(2), 0; 0, 1, 0, offsets(2)];
end
end
