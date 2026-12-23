function testRotorMassProperties()
% Mass, center of mass and transverse inertia against the rotor cut into thin slices plus its disks.
parameters = amb.defaultParameters();
rotor = amb.model.rotorProperties(parameters);
slices = 4000;
radius = parameters.shaft.diameter_m / 2;
width = parameters.shaft.length_m / slices;
z = ((1:slices) - 0.5) * width;
sliceMass = parameters.shaft.density_kgpm3 * pi * radius^2 * width;
masses = [repmat(sliceMass, slices, 1); parameters.disks.table(:, 1)];
positions = [z(:); parameters.disks.table(:, 4)];
own = [repmat(sliceMass * (radius^2 / 4 + width^2 / 12), slices, 1); parameters.disks.table(:, 3)];
mass = sum(masses);
center = sum(masses .* positions) / mass;
inertia = sum(own + masses .* (positions - center).^2);
assert(abs(rotor.mass - mass) / mass < 1e-12, 'mass differs');
assert(abs(rotor.center_m - center) < 1e-9, 'center of mass differs');
assert(abs(rotor.transverseInertia - inertia) / inertia < 1e-6, ...
    'transverse inertia differs by %.2e', abs(rotor.transverseInertia - inertia) / inertia);
end
