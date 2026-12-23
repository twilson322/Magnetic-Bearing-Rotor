function plant = linearPlant(spin, q, p)
%LINEARPLANT The rotor, magnets, coils and amplifier linearized at the bearing centers, with the magnets
%   carrying the weight, and spin speed spin (rad/s), without the voltage limit. States [r; rDot; coilCurrent; forceCurrent] (16), inputs the four
%   current references, outputs the four sensor displacements [Ax, Ay, Bx, By].
L = p.coil.inductance_H;
Tb = q.toBearings;
A = zeros(16);
B = zeros(16, 4);
A(1:4, 5:8) = eye(4);
A(5:8, 1:4) = q.massMatrix \ (Tb' * diag(q.channelStiffness) * Tb);
A(5:8, 5:8) = -spin * (q.massMatrix \ q.gyroscopic);
A(5:8, 13:16) = q.massMatrix \ (Tb' * q.forceCurrentGain);
A(9:12, 9:12) = -(q.amplifierGain + p.coil.resistance_ohm) / L * eye(4);
A(9:12, 5:8) = -q.forceCurrentGain / L * Tb;
B(9:12, :) = q.amplifierGain / L * eye(4);
A(13:16, 9:12) = eye(4) / p.coil.eddyLag_s;
A(13:16, 13:16) = -eye(4) / p.coil.eddyLag_s;
plant.A = A;
plant.B = B;
plant.C = [q.toSensors, zeros(4, 12)];
end
