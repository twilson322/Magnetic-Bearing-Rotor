function k = design(spin, r, p)
%DESIGN Sampled multivariable controller for the flexible rotor at spin (rad/s): LQR gains on the rotor's
%   state and on four sensor integrators, and a Kalman filter on the four sensors. The design model keeps
%   the rigid modes and the first p.lqg.designModes bending modes. The command uses the state predicted
%   from the previous sample, which leaves a whole sample for computing it. Run it as
%     command = -K * [xHat; z];  xHat = A * xHat + B * command + L * (y - C * xHat);  z = z + period * y.
g = p.lqg;
m = 2 + g.designModes;
kept = r;
kept.modes = m;
kept.frequency_radps = r.frequency_radps(1:m);
kept.shape = @(z) r.shape(z) * eye(r.modes, m);
half = [1:m, r.modes + (1:m)];
kept.gyroscopic = r.gyroscopic(half, half);
sys = amb.flex.plant(spin, kept, p);
period = 1 / p.control.rate_Hz;
n = size(sys.A, 1);
block = expm([sys.A, sys.B; zeros(4, n + 4)] * period);
k.A = block(1:n, 1:n);
k.B = block(1:n, n + 1:end);
k.C = sys.C;
k.period = period;

% Disturbance forces at the bearings, plus some that push only on the bending modes.
i = sys.index;
bending = [3:m, m + (3:m)];
input = zeros(n, 4 + numel(bending));
input(i.qd, 1:4) = sys.bearing' * g.forceNoise_N;
modalForce = max(abs(r.shape(p.unbalance.position_m) * eye(r.modes, m)));
input(i.qd(bending), 5:end) = g.bendingForceNoise_N * modalForce * eye(numel(bending));
% Treated as white with the force's variance over one sample.
spread = expm([sys.A, input; zeros(size(input, 2), n + size(input, 2))] * period);
drive = spread(1:n, n + 1:end);
P = amb.control.solveDiscreteRiccati(k.A', k.C', drive * drive' + 1e-18 * eye(n), g.sensorNoise_m^2 * eye(4));
k.L = k.A * P * k.C' / (g.sensorNoise_m^2 * eye(4) + k.C * P * k.C');

augmentedA = [k.A, zeros(n, 4); period * k.C, eye(4)];
augmentedB = [k.B; zeros(4)];
weight = blkdiag(k.C' * k.C / g.displacementReference_m^2, eye(4) / g.integralReference_ms^2);
% Weighting the bending modes' speed asks the magnets to damp them.
speeds = i.qd(bending);
weight(speeds, speeds) = weight(speeds, speeds) + eye(numel(speeds)) / g.bendingSpeedReference^2;
effort = eye(4) / g.currentReference_A^2;
X = amb.control.solveDiscreteRiccati(augmentedA, augmentedB, weight + 1e-9 * eye(n + 4), effort);
k.K = (effort + augmentedB' * X * augmentedB) \ (augmentedB' * X * augmentedA);
k.spin = spin;
end
