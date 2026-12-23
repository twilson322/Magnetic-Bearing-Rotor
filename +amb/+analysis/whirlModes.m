function modes = whirlModes(spin, rotor, parameters)
%WHIRLMODES The closed loop's four rigid-body whirl modes at spin (rad/s), sorted into forward and
%   backward by the direction their orbit turns relative to the spin, then by frequency. Each field
%   holds [lower, upper] frequencies (Hz) and damping ratios. A mode is forward when its orbit at
%   the bearings turns the same way as the spin (x leads y).
loop = amb.control.closedLoop(spin, rotor, parameters);
[vectors, values] = eig(loop.A);
s = log(diag(values)) / (1 / parameters.control.rate_Hz);
frequency = abs(s) / (2 * pi);
damping = -real(s) ./ abs(s);
pick = find(imag(s) > 0 & frequency > 20 & frequency < 400 & damping < 0.95);
if numel(pick) ~= 4
    error('amb:modeCount', 'expected four rigid-body whirl modes at %.0f rpm, found %d', ...
        spin * 30 / pi, numel(pick));
end
turn = zeros(4, 1);
for n = 1:4
    atBearings = rotor.toBearings * vectors(1:4, pick(n));
    turn(n) = -imag(conj(atBearings(1)) * atBearings(2) + conj(atBearings(3)) * atBearings(4));
end
[~, order] = sort(turn, 'descend');
forward = pick(order(1:2));
backward = pick(order(3:4));
[modes.forward_Hz, f] = sort(frequency(forward).');
modes.forwardDamping = damping(forward(f)).';
[modes.backward_Hz, b] = sort(frequency(backward).');
modes.backwardDamping = damping(backward(b)).';
modes.maxMagnitude = max(loop.magnitude);
end
