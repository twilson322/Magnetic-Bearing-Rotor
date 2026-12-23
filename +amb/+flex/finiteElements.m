function rotor = finiteElements(parameters)
%FINITEELEMENTS The flexible rotor in modal coordinates. Each plane has a displacement and a slope
%   shapeAt every node, with Timoshenko beam elements (shear and rotary inertia included) and rigid
%   disks. Modes are those of the free, non-spinning rotor: two rigid-body modes, then
%   parameters.flex.bendingModes bending modes, mass-normalized. Coordinates [x modes; y modes] with
%   the spin along +z. rotor.frequency_radps holds the modes' frequencies, rotor.shape(z)
%   interpolates the modes shapeAt an axial position, rotor.gyroscopic multiplies spin * qDot, and
%   rotor.nodeZ and rotor.nodeShape are for drawing.
shaft = parameters.shaft;
flex = parameters.flex;
elements = flex.elements;
L = shaft.length_m / elements;
area = pi * shaft.diameter_m^2 / 4;
I = pi * shaft.diameter_m^4 / 64;
youngModulus = flex.youngModulus_Pa;
G = youngModulus / (2 * (1 + flex.poissonRatio));
kappa = 6 * (1 + flex.poissonRatio) / (7 + 6 * flex.poissonRatio);
phi = 12 * youngModulus * I / (kappa * G * area * L^2);
stiffness = youngModulus * I / ((1 + phi) * L^3) * [12, 6 * L, -12, 6 * L;
    6 * L, (4 + phi) * L^2, -6 * L, (2 - phi) * L^2;
    -12, -6 * L, 12, -6 * L;
    6 * L, (2 - phi) * L^2, -6 * L, (4 + phi) * L^2];
[point, weight] = deal([-1, 1, -1, 1] .* sqrt(3 / 7 + [-2, -2, 2, 2] / 7 * sqrt(6 / 5)), ...
    [18 + sqrt(30), 18 + sqrt(30), 18 - sqrt(30), 18 - sqrt(30)] / 36);
mass = zeros(4);
polar = zeros(4);
for pointIndex = 1:4
    [N, slope] = shapes((point(pointIndex) + 1) / 2, L, phi);
    mass = mass + weight(pointIndex) * L / 2 * shaft.density_kgpm3 * ...
        (area * (N' * N) + I * (slope' * slope));
    polar = polar + weight(pointIndex) * L / 2 * shaft.density_kgpm3 * 2 * I * (slope' * slope);
end
count = 2 * (elements + 1);
[M, K, J] = deal(zeros(count));
for element = 1:elements
    own = 2 * element - 1 + (0:3);
    M(own, own) = M(own, own) + mass;
    K(own, own) = K(own, own) + stiffness;
    J(own, own) = J(own, own) + polar;
end
for tableIndex = 1:size(parameters.disks.table, 1)
    disk = parameters.disks.table(tableIndex, :);
    [N, slope] = shapeAt(disk(4));
    M = M + disk(1) * (N' * N) + disk(3) * (slope' * slope);
    J = J + disk(2) * (slope' * slope);
end
[vectors, values] = eig((K + K') / 2, (M + M') / 2);
[values, order] = sort(real(diag(values)));
kept = order(1:2 + flex.bendingModes);
modes = real(vectors(:, kept));
modes = modes ./ sqrt(sum(modes .* (M * modes), 1));
keptCount = numel(kept);
rotor.frequency_radps = [0; 0; sqrt(values(3:keptCount))];
rotor.modes = keptCount;
rotor.shape = @(z) shapeAt(z) * modes;
rotor.slope = @(z) nthargout(2, @shapeAt, z) * modes;
polarModal = modes' * J * modes;
% Slope in x is a rotation about +y and slope in y about -x, so the spin couples the planes this
% way.
rotor.gyroscopic = [zeros(keptCount), polarModal; -polarModal, zeros(keptCount)];
rotor.nodeZ = (0:elements)' * L;
rotor.nodeShape = modes(1:2:end, :);
unit = zeros(count, 1);
unit(1:2:end) = 1;
rotor.weightVector = modes' * (M * unit);
rotor.mass = unit' * M * unit;

    function [N, slope] = shapeAt(z)
        containing = min(elements, floor(z / L) + 1);
        [local, localSlope] = shapes(z / L - (containing - 1), L, phi);
        N = zeros(1, count);
        slope = zeros(1, count);
        N(2 * containing - 1 + (0:3)) = local;
        slope(2 * containing - 1 + (0:3)) = localSlope;
    end
end

function [N, slope] = shapes(position, L, phi)
% Displacement and section rotation of a Timoshenko element at x from 0 to 1.
shearShare = 1 / (1 + phi);
N = shearShare * [1 - 3 * position^2 + 2 * position^3 + phi * (1 - position), ...
    L * (position - 2 * position^2 + position^3 + phi / 2 * (position - position^2)), ...
    3 * position^2 - 2 * position^3 + phi * position, ...
    L * (-position^2 + position^3 + phi / 2 * (position^2 - position))];
slope = shearShare * ...
    [6 / L * (position^2 - position), 1 - 4 * position + 3 * position^2 + phi * (1 - position), ...
    6 / L * (position - position^2), 3 * position^2 - 2 * position + phi * position];
end
