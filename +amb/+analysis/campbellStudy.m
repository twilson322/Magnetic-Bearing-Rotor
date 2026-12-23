function result = campbellStudy(p)
%CAMPBELLSTUDY Closed-loop whirl frequencies against spin speed, the forward critical speeds where the
%   once-per-revolution line crosses them, and an independent check of the gyroscopic model: the rotor
%   on undamped springs solved in real coordinates against the complex-coordinate quartic.
q = amb.model.rotorProperties(p);
rpm = p.speed.campbell_rpm;
n = numel(rpm);
result.rpm = rpm;
result.forward_Hz = zeros(n, 2);
result.backward_Hz = zeros(n, 2);
result.forwardDamping = zeros(n, 2);
result.backwardDamping = zeros(n, 2);
result.maxMagnitude = zeros(n, 1);
for k = 1:n
    m = amb.analysis.whirlModes(rpm(k) * pi / 30, q, p);
    result.forward_Hz(k, :) = m.forward_Hz;
    result.backward_Hz(k, :) = m.backward_Hz;
    result.forwardDamping(k, :) = m.forwardDamping;
    result.backwardDamping(k, :) = m.backwardDamping;
    result.maxMagnitude(k) = m.maxMagnitude;
end
synchronous_Hz = rpm(:) / 60;
result.critical_rpm = zeros(1, 2);
for j = 1:2
    above = synchronous_Hz - result.forward_Hz(:, j);
    k = find(above(1:end - 1) < 0 & above(2:end) >= 0, 1);
    result.critical_rpm(j) = rpm(k) + (rpm(k + 1) - rpm(k)) * (-above(k)) / (above(k + 1) - above(k));
end

% Spring check: stiffness equal to the controller's proportional stiffness less the magnets' negative one.
stiffness = q.forceCurrentGain * p.control.proportional_Apm - q.negativeStiffness;
checkRpm = 0:2500:p.speed.max_rpm;
result.springCheck.rpm = checkRpm;
result.springCheck.stiffness_Npm = stiffness;
result.springCheck.forwardModel_Hz = zeros(numel(checkRpm), 2);
result.springCheck.backwardModel_Hz = zeros(numel(checkRpm), 2);
result.springCheck.forwardQuartic_Hz = zeros(numel(checkRpm), 2);
result.springCheck.backwardQuartic_Hz = zeros(numel(checkRpm), 2);
for k = 1:numel(checkRpm)
    spin = checkRpm(k) * pi / 30;
    [fwd, bwd] = springModel(spin, stiffness, q);
    result.springCheck.forwardModel_Hz(k, :) = fwd / (2 * pi);
    result.springCheck.backwardModel_Hz(k, :) = bwd / (2 * pi);
    [fq, bq] = amb.model.springRotorWhirl(spin, stiffness, q);
    result.springCheck.forwardQuartic_Hz(k, :) = fq.' / (2 * pi);
    result.springCheck.backwardQuartic_Hz(k, :) = bq.' / (2 * pi);
end
difference = abs([result.springCheck.forwardModel_Hz - result.springCheck.forwardQuartic_Hz, result.springCheck.backwardModel_Hz - result.springCheck.backwardQuartic_Hz]);
result.springCheck.largestRelativeDifference = max(max(difference ./ [result.springCheck.forwardQuartic_Hz, result.springCheck.backwardQuartic_Hz]));
end

function [forward, backward] = springModel(spin, stiffness, q)
% The real-coordinate model the simulation uses, with springs in place of the magnets and controller.
K = q.toBearings' * stiffness * q.toBearings;
A = [zeros(4), eye(4); -(q.massMatrix \ K), -spin * (q.massMatrix \ q.gyroscopic)];
[vectors, values] = eig(A);
lambda = diag(values);
pick = find(imag(lambda) > 0);
turn = zeros(numel(pick), 1);
for n = 1:numel(pick)
    atBearings = q.toBearings * vectors(1:4, pick(n));
    turn(n) = -imag(conj(atBearings(1)) * atBearings(2) + conj(atBearings(3)) * atBearings(4));
end
w = imag(lambda(pick));
[~, order] = sort(turn, 'descend');
forward = sort(w(order(1:2))).';
backward = sort(w(order(3:4))).';
end
