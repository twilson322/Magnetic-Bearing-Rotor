function plant = linearPlant(spin, rotor, parameters)
%LINEARPLANT The rotor, magnets, coils and amplifier linearized at the bearing centers, with the
%   magnets carrying the weight, and spin speed spin (rad/s), without the voltage limit. States [r;
%   rDot; coilCurrent; forceCurrent] (16), inputs the four current references, outputs the four
%   sensor displacements [Ax, Ay, Bx, By].
inductance = parameters.coil.inductance_H;
toBearings = rotor.toBearings;
A = zeros(16);
B = zeros(16, 4);
A(1:4, 5:8) = eye(4);
A(5:8, 1:4) = rotor.massMatrix \ (toBearings' * diag(rotor.channelStiffness) * toBearings);
A(5:8, 5:8) = -spin * (rotor.massMatrix \ rotor.gyroscopic);
A(5:8, 13:16) = rotor.massMatrix \ (toBearings' * rotor.forceCurrentGain);
A(9:12, 9:12) = -(rotor.amplifierGain + parameters.coil.resistance_ohm) / inductance * eye(4);
A(9:12, 5:8) = -rotor.forceCurrentGain / inductance * toBearings;
B(9:12, :) = rotor.amplifierGain / inductance * eye(4);
A(13:16, 9:12) = eye(4) / parameters.coil.eddyLag_s;
A(13:16, 13:16) = -eye(4) / parameters.coil.eddyLag_s;
plant.A = A;
plant.B = B;
plant.C = [rotor.toSensors, zeros(4, 12)];
end
