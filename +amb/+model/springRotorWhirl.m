function [forward, backward] = springRotorWhirl(spin, stiffness, rotor)
%SPRINGROTORWHIRL Whirl frequencies (rad/s) of the rigid rotor on isotropic undamped springs of the
%   given stiffness (N/m) at both bearings, from the characteristic polynomial in complex
%   coordinates z = x + i*y and theta = slopeX + i*slopeY. A forward whirl turns the same way as the
%   spin. This is independent of the real state-space model and checks its gyroscopic signs.
K = rotor.toBearings(1:2:end, [1, 3])' * stiffness * rotor.toBearings(1:2:end, [1, 3]);
mass = rotor.mass;
transverseInertia = rotor.transverseInertia;
polarInertia = rotor.polarInertia;
% det([K11 - m*w^2, K12; K21, K22 - transverseInertia*w^2 + polarInertia*spin*w]) = 0, a quartic in
% w.
c4 = mass * transverseInertia;
c3 = -mass * polarInertia * spin;
cosineSquared = -(mass * K(2, 2) + transverseInertia * K(1, 1));
c1 = K(1, 1) * polarInertia * spin;
c0 = K(1, 1) * K(2, 2) - K(1, 2) * K(2, 1);
frequencies = roots([c4, c3, cosineSquared, c1, c0]);
frequencies = real(frequencies(abs(imag(frequencies)) < 1e-6 * max(abs(frequencies))));
forward = sort(frequencies(frequencies > 0));
backward = sort(-frequencies(frequencies < 0));
end
