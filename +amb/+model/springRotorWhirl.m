function [forward, backward] = springRotorWhirl(spin, stiffness, q)
%SPRINGROTORWHIRL Whirl frequencies (rad/s) of the rigid rotor on isotropic undamped springs of the given
%   stiffness (N/m) at both bearings, from the characteristic polynomial in complex coordinates
%   z = x + i*y and theta = slopeX + i*slopeY. A forward whirl turns the same way as the spin. This is
%   independent of the real state-space model and checks its gyroscopic signs.
K = q.toBearings(1:2:end, [1, 3])' * stiffness * q.toBearings(1:2:end, [1, 3]);
m = q.mass;
It = q.transverseInertia;
Ip = q.polarInertia;
% det([K11 - m*w^2, K12; K21, K22 - It*w^2 + Ip*spin*w]) = 0, a quartic in w.
c4 = m * It;
c3 = -m * Ip * spin;
c2 = -(m * K(2, 2) + It * K(1, 1));
c1 = K(1, 1) * Ip * spin;
c0 = K(1, 1) * K(2, 2) - K(1, 2) * K(2, 1);
w = roots([c4, c3, c2, c1, c0]);
w = real(w(abs(imag(w)) < 1e-6 * max(abs(w))));
forward = sort(w(w > 0));
backward = sort(-w(w < 0));
end
