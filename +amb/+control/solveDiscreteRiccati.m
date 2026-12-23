function X = solveDiscreteRiccati(A, B, Q, R)
%SOLVEDISCRETERICCATI Stabilizing solution of X = A'XA - A'XB(R + B'XB)^-1B'XA + Q by the
%   structure-preserving doubling algorithm, which squares the closed loop's step count every pass.
n = size(A, 1);
G = B * (R \ B');
H = Q;
for pass = 1:60
    W = eye(n) + G * H;
    V = W \ A;
    Gnext = G + A * (W \ G) * A';
    Hnext = H + A' * H * V;
    A = A * V;
    change = norm(Hnext - H, 'fro') / max(norm(Hnext, 'fro'), eps);
    G = (Gnext + Gnext') / 2;
    H = (Hnext + Hnext') / 2;
    if change < 1e-13
        X = H;
        return
    end
end
error('amb:riccati', 'the discrete Riccati iteration did not converge (last change %g)', change);
end
