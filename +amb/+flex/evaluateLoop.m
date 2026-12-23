function result = evaluateLoop(spin, controller, rotor, parameters, frequencies_Hz)
%EVALUATELOOP The sampled loop of the flexible rotor at spin (rad/s) under controller: the largest
%   eigenvalue magnitude, the least damped mode, and the sensitivity of each channel as ISO 14839-3
%   measures it, with all loops closed.
sys = amb.flex.plant(spin, rotor, parameters);
period = 1 / parameters.control.rate_Hz;
n = size(sys.A, 1);
block = expm([sys.A, sys.B; zeros(4, n + 4)] * period);
A = block(1:n, 1:n);
B = block(1:n, n + 1:end);
C = sys.C;
terms = controller;
m = size(terms.Ac, 1);
if terms.delayed
    closed = [A, zeros(n, m), B;
        terms.Bc * C, terms.Ac, zeros(m, 4);
        terms.Dc * C, terms.Cc, zeros(4)];
else
    closed = [A, B * terms.Cc; terms.Bc * C, terms.Ac];
end
z = eig(closed);
s = log(z) / period;
result.radius = max(abs(z));
oscillating = abs(imag(s)) > 2 * pi & abs(s) < 2 * pi * 2500;
damping = -real(s) ./ abs(s);
result.leastDamping = min(damping(oscillating));
result.poles = s;
result.closed = closed;
if nargin < 5
    return
end
[plantVectors, plantValues] = eig(A);
[controlVectors, controlValues] = eig(terms.Ac);
plantLeft = C * plantVectors;
plantRight = plantVectors \ B;
controlLeft = terms.Cc * controlVectors;
controlRight = controlVectors \ terms.Bc;
magnitude = zeros(4, numel(frequencies_Hz));
for frequencyIndex = 1:numel(frequencies_Hz)
    point = exp(2i * pi * frequencies_Hz(frequencyIndex) * period);
    P = plantLeft * (plantRight ./ (point - diag(plantValues)));
    K = controlLeft * (controlRight ./ (point - diag(controlValues))) + terms.Dc;
    if terms.delayed
        K = K / point;
    end
    magnitude(:, frequencyIndex) = abs(diag(inv(eye(4) - K * P)));
end
result.magnitude = magnitude;
result.peak = max(magnitude(:));
end
