function r = finiteElements(p)
%FINITEELEMENTS The flexible rotor in modal coordinates. Each plane has a displacement and a slope at every
%   node, with Timoshenko beam elements (shear and rotary inertia included) and rigid disks.
%   Modes are those of the free, non-spinning rotor: two rigid-body modes, then p.flex.bendingModes
%   bending modes, mass-normalized. Coordinates [x modes; y modes] with the spin along +z.
%   r.frequency_radps holds the modes' frequencies, r.shape(z) interpolates the modes at an axial
%   position, r.gyroscopic multiplies spin * qDot, and r.nodeZ and r.nodeShape are for drawing.
s = p.shaft;
f = p.flex;
n = f.elements;
L = s.length_m / n;
area = pi * s.diameter_m^2 / 4;
I = pi * s.diameter_m^4 / 64;
E = f.youngModulus_Pa;
G = E / (2 * (1 + f.poissonRatio));
kappa = 6 * (1 + f.poissonRatio) / (7 + 6 * f.poissonRatio);
phi = 12 * E * I / (kappa * G * area * L^2);
stiffness = E * I / ((1 + phi) * L^3) * [12, 6 * L, -12, 6 * L; 6 * L, (4 + phi) * L^2, -6 * L, (2 - phi) * L^2; -12, -6 * L, 12, -6 * L; 6 * L, (2 - phi) * L^2, -6 * L, (4 + phi) * L^2];
[point, weight] = deal([-1, 1, -1, 1] .* sqrt(3 / 7 + [-2, -2, 2, 2] / 7 * sqrt(6 / 5)), [18 + sqrt(30), 18 + sqrt(30), 18 - sqrt(30), 18 - sqrt(30)] / 36);
mass = zeros(4);
polar = zeros(4);
for g = 1:4
    [N, slope] = shapes((point(g) + 1) / 2, L, phi);
    mass = mass + weight(g) * L / 2 * s.density_kgpm3 * (area * (N' * N) + I * (slope' * slope));
    polar = polar + weight(g) * L / 2 * s.density_kgpm3 * 2 * I * (slope' * slope);
end
count = 2 * (n + 1);
[M, K, J] = deal(zeros(count));
for e = 1:n
    own = 2 * e - 1 + (0:3);
    M(own, own) = M(own, own) + mass;
    K(own, own) = K(own, own) + stiffness;
    J(own, own) = J(own, own) + polar;
end
for d = 1:size(p.disks.table, 1)
    disk = p.disks.table(d, :);
    [N, slope] = at(disk(4));
    M = M + disk(1) * (N' * N) + disk(3) * (slope' * slope);
    J = J + disk(2) * (slope' * slope);
end
[vectors, values] = eig((K + K') / 2, (M + M') / 2);
[values, order] = sort(real(diag(values)));
kept = order(1:2 + f.bendingModes);
modes = real(vectors(:, kept));
modes = modes ./ sqrt(sum(modes .* (M * modes), 1));
m = numel(kept);
r.frequency_radps = [0; 0; sqrt(values(3:m))];
r.modes = m;
r.shape = @(z) at(z) * modes;
r.slope = @(z) nthargout(2, @at, z) * modes;
polarModal = modes' * J * modes;
% Slope in x is a rotation about +y and slope in y about -x, so the spin couples the planes this way.
r.gyroscopic = [zeros(m), polarModal; -polarModal, zeros(m)];
r.nodeZ = (0:n)' * L;
r.nodeShape = modes(1:2:end, :);
unit = zeros(count, 1);
unit(1:2:end) = 1;
r.weightVector = modes' * (M * unit);
r.mass = unit' * M * unit;

    function [N, slope] = at(z)
        e_ = min(n, floor(z / L) + 1);
        [local, localSlope] = shapes(z / L - (e_ - 1), L, phi);
        N = zeros(1, count);
        slope = zeros(1, count);
        N(2 * e_ - 1 + (0:3)) = local;
        slope(2 * e_ - 1 + (0:3)) = localSlope;
    end
end

function [N, slope] = shapes(x, L, phi)
% Displacement and section rotation of a Timoshenko element at x from 0 to 1.
c = 1 / (1 + phi);
N = c * [1 - 3 * x^2 + 2 * x^3 + phi * (1 - x), L * (x - 2 * x^2 + x^3 + phi / 2 * (x - x^2)), 3 * x^2 - 2 * x^3 + phi * x, L * (-x^2 + x^3 + phi / 2 * (x^2 - x))];
slope = c * [6 / L * (x^2 - x), 1 - 4 * x + 3 * x^2 + phi * (1 - x), 6 / L * (x - x^2), 3 * x^2 - 2 * x + phi * x];
end
