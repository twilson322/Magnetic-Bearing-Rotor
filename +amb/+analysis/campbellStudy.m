function result = campbellStudy(parameters)
%CAMPBELLSTUDY Closed-loop whirl frequencies against spin speed, the forward critical speeds where
%   the once-per-revolution line crosses them, and an independent check of the gyroscopic model: the
%   rotor on undamped springs solved in real coordinates against the complex-coordinate quartic.
rotor = amb.model.rotorProperties(parameters);
rpm = parameters.speed.campbell_rpm;
speedCount = numel(rpm);
result.rpm = rpm;
result.forward_Hz = zeros(speedCount, 2);
result.backward_Hz = zeros(speedCount, 2);
result.forwardDamping = zeros(speedCount, 2);
result.backwardDamping = zeros(speedCount, 2);
result.maxMagnitude = zeros(speedCount, 1);
for speedIndex = 1:speedCount
    modes = amb.analysis.whirlModes(rpm(speedIndex) * pi / 30, rotor, parameters);
    result.forward_Hz(speedIndex, :) = modes.forward_Hz;
    result.backward_Hz(speedIndex, :) = modes.backward_Hz;
    result.forwardDamping(speedIndex, :) = modes.forwardDamping;
    result.backwardDamping(speedIndex, :) = modes.backwardDamping;
    result.maxMagnitude(speedIndex) = modes.maxMagnitude;
end
synchronous_Hz = rpm(:) / 60;
result.critical_rpm = zeros(1, 2);
for modeIndex = 1:2
    above = synchronous_Hz - result.forward_Hz(:, modeIndex);
    speedIndex = find(above(1:end - 1) < 0 & above(2:end) >= 0, 1);
    result.critical_rpm(modeIndex) = rpm(speedIndex) + (rpm(speedIndex + 1) - rpm(speedIndex)) * ...
        (-above(speedIndex)) / (above(speedIndex + 1) - above(speedIndex));
end

% Spring check: stiffness equal to the controller's proportional stiffness less the magnets'
% negative one.
stiffness = rotor.forceCurrentGain * parameters.control.proportional_Apm - rotor.negativeStiffness;
checkRpm = 0:2500:parameters.speed.max_rpm;
result.springCheck.rpm = checkRpm;
result.springCheck.stiffness_Npm = stiffness;
result.springCheck.forwardModel_Hz = zeros(numel(checkRpm), 2);
result.springCheck.backwardModel_Hz = zeros(numel(checkRpm), 2);
result.springCheck.forwardQuartic_Hz = zeros(numel(checkRpm), 2);
result.springCheck.backwardQuartic_Hz = zeros(numel(checkRpm), 2);
for speedIndex = 1:numel(checkRpm)
    spin = checkRpm(speedIndex) * pi / 30;
    [fwd, bwd] = springModel(spin, stiffness, rotor);
    result.springCheck.forwardModel_Hz(speedIndex, :) = fwd / (2 * pi);
    result.springCheck.backwardModel_Hz(speedIndex, :) = bwd / (2 * pi);
    [forwardModes, backwardModes] = amb.model.springRotorWhirl(spin, stiffness, rotor);
    result.springCheck.forwardQuartic_Hz(speedIndex, :) = forwardModes.' / (2 * pi);
    result.springCheck.backwardQuartic_Hz(speedIndex, :) = backwardModes.' / (2 * pi);
end
difference = abs([result.springCheck.forwardModel_Hz - result.springCheck.forwardQuartic_Hz, ...
    result.springCheck.backwardModel_Hz - result.springCheck.backwardQuartic_Hz]);
result.springCheck.largestRelativeDifference = ...
    max(max(difference ./ ...
    [result.springCheck.forwardQuartic_Hz, result.springCheck.backwardQuartic_Hz]));
end

function [forward, backward] = springModel(spin, stiffness, rotor)
% The real-coordinate model the simulation uses, with springs in place of the magnets and
% controller.
K = rotor.toBearings' * stiffness * rotor.toBearings;
A = [zeros(4), eye(4); -(rotor.massMatrix \ K), -spin * (rotor.massMatrix \ rotor.gyroscopic)];
[vectors, values] = eig(A);
lambda = diag(values);
pick = find(imag(lambda) > 0);
turn = zeros(numel(pick), 1);
for pickIndex = 1:numel(pick)
    atBearings = rotor.toBearings * vectors(1:4, pick(pickIndex));
    turn(pickIndex) = -imag(conj(atBearings(1)) * atBearings(2) + ...
        conj(atBearings(3)) * atBearings(4));
end
frequency = imag(lambda(pick));
if spin == 0
    % Without spin every mode comes as an equal forward and backward pair, so turn is only noise.
    paired = sort(frequency).';
    forward = paired([1, 3]);
    backward = paired([2, 4]);
    return
end
[~, order] = sort(turn, 'descend');
forward = sort(frequency(order(1:2))).';
backward = sort(frequency(order(3:4))).';
end
