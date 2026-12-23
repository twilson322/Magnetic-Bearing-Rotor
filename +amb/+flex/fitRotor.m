function fit = fitRotor(response, frequencies, p)
%FITROTOR Shaft stiffness, magnet force gain and magnet negative stiffness that make the flexible model
%   match a measured response, by Gauss-Newton on the logarithm of the response's magnitudes
%   at the bearing that was driven. The much smaller motion at the other bearing is mostly noise.
%   Each is a factor on the model's value.
measured = log(abs([squeeze(response(1, 1, :)); squeeze(response(2, 2, :))]));
% Near a resonance the error has many local minima, so the shaft's stiffness starts from a scan.
scan = 0.5:0.02:1.5;
errors = arrayfun(@(modulus) norm(predicted([modulus; 1; 1], frequencies, p) - measured), scan);
[~, best] = min(errors);
factors = [scan(best); 1; 1];
residual = predicted(factors, frequencies, p) - measured;
fit.history = norm(residual) / sqrt(numel(residual));
damping = 1e-2;
for pass = 1:40
    J = zeros(numel(residual), 3);
    for k = 1:3
        moved = factors;
        moved(k) = moved(k) + 1e-4;
        J(:, k) = (predicted(moved, frequencies, p) - measured - residual) / 1e-4;
    end
    trial = factors - (J' * J + damping * diag(diag(J' * J))) \ (J' * residual);
    next = predicted(trial, frequencies, p) - measured;
    if norm(next) < norm(residual)
        converged = norm(trial - factors) < 1e-6;
        factors = trial;
        residual = next;
        damping = damping / 5;
        fit.history(end + 1) = norm(residual) / sqrt(numel(residual));
        if converged
            break
        end
    else
        damping = damping * 5;
    end
end
fit.modulus = factors(1);
fit.forceGain = factors(2);
fit.negativeStiffness = factors(3);
fit.rmsLogError = fit.history(end);
end

function values = predicted(factors, frequencies, p)
p.flex.youngModulus_Pa = p.flex.youngModulus_Pa * factors(1);
p.magnetScale = factors(2:3)';
sys = amb.flex.plant(0, amb.flex.finiteElements(p), p);
period = 1 / p.control.rate_Hz;
n = size(sys.A, 1);
block = expm([sys.A, sys.B; zeros(4, n + 4)] * period);
A = block(1:n, 1:n);
B = block(1:n, [n + 1, n + 3]);
C = sys.C([1, 3], :);
response = zeros(numel(frequencies), 2, 2);
for f = 1:numel(frequencies)
    response(f, :, :) = C * ((exp(2i * pi * frequencies(f) * period) * eye(n) - A) \ B);
end
values = log(abs([response(:, 1, 1); response(:, 2, 2)]));
end
