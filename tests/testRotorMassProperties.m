function testRotorMassProperties()
% Mass, center of mass and transverse inertia against the rotor cut into thin slices plus its disks.
p = amb.defaultParameters();
q = amb.model.rotorProperties(p);
slices = 4000;
radius = p.shaft.diameter_m / 2;
width = p.shaft.length_m / slices;
z = ((1:slices) - 0.5) * width;
sliceMass = p.shaft.density_kgpm3 * pi * radius^2 * width;
masses = [repmat(sliceMass, slices, 1); p.disks.table(:, 1)];
positions = [z(:); p.disks.table(:, 4)];
own = [repmat(sliceMass * (radius^2 / 4 + width^2 / 12), slices, 1); p.disks.table(:, 3)];
mass = sum(masses);
center = sum(masses .* positions) / mass;
inertia = sum(own + masses .* (positions - center).^2);
assert(abs(q.mass - mass) / mass < 1e-12, 'mass differs');
assert(abs(q.center_m - center) < 1e-9, 'center of mass differs');
assert(abs(q.transverseInertia - inertia) / inertia < 1e-6, 'transverse inertia differs by %.2e', abs(q.transverseInertia - inertia) / inertia);
end
