function controller = design(spin, rotor, parameters)
%DESIGN Sampled multivariable controller for the flexible rotor at spin (rad/s): LQR gains on the
%   rotor's state and on four sensor integrators, and a Kalman filter on the four sensors. The
%   design model keeps the rigid modes and the first parameters.lqg.designModes bending modes. The
%   command uses the state predicted from the previous sample, which leaves a whole sample for
%   computing it. Run it as
%     command = -K * [xHat; z]; xHat = A * xHat + B * command + L * (y - C * xHat); z = z + period *
%     y.
lqg = parameters.lqg;
stateCount = 2 + lqg.designModes;
kept = rotor;
kept.modes = stateCount;
kept.frequency_radps = rotor.frequency_radps(1:stateCount);
kept.shape = @(z) rotor.shape(z) * eye(rotor.modes, stateCount);
half = [1:stateCount, rotor.modes + (1:stateCount)];
kept.gyroscopic = rotor.gyroscopic(half, half);
sys = amb.flex.plant(spin, kept, parameters);
period = 1 / parameters.control.rate_Hz;
n = size(sys.A, 1);
block = expm([sys.A, sys.B; zeros(4, n + 4)] * period);
controller.A = block(1:n, 1:n);
controller.B = block(1:n, n + 1:end);
controller.C = sys.C;
controller.period = period;

% Disturbance forces at the bearings, plus some that push only on the bending modes.
index = sys.index;
bending = [3:stateCount, stateCount + (3:stateCount)];
input = zeros(n, 4 + numel(bending));
input(index.qd, 1:4) = sys.bearing' * lqg.forceNoise_N;
modalForce = max(abs(rotor.shape(parameters.unbalance.position_m) * eye(rotor.modes, stateCount)));
input(index.qd(bending), 5:end) = lqg.bendingForceNoise_N * modalForce * eye(numel(bending));
% Treated as white with the force's variance over one sample.
spread = expm([sys.A, input; zeros(size(input, 2), n + size(input, 2))] * period);
drive = spread(1:n, n + 1:end);
P = amb.control.solveDiscreteRiccati(controller.A', controller.C', ...
    drive * drive' + 1e-18 * eye(n), lqg.sensorNoise_m^2 * eye(4));
controller.L = controller.A * P * controller.C' / ...
    (lqg.sensorNoise_m^2 * eye(4) + controller.C * P * controller.C');

augmentedA = [controller.A, zeros(n, 4); period * controller.C, eye(4)];
augmentedB = [controller.B; zeros(4)];
weight = blkdiag(controller.C' * controller.C / lqg.displacementReference_m^2, ...
    eye(4) / lqg.integralReference_ms^2);
% Weighting the bending modes' speed asks the magnets to damp them.
speeds = index.qd(bending);
weight(speeds, speeds) = weight(speeds, speeds) + eye(numel(speeds)) / lqg.bendingSpeedReference^2;
effort = eye(4) / lqg.currentReference_A^2;
X = amb.control.solveDiscreteRiccati(augmentedA, augmentedB, weight + 1e-9 * eye(n + 4), effort);
controller.K = (effort + augmentedB' * X * augmentedB) \ (augmentedB' * X * augmentedA);
controller.spin = spin;
end
