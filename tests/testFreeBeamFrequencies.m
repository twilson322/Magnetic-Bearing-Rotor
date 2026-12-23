function testFreeBeamFrequencies()
%TESTFREEBEAMFREQUENCIES A thin bare shaft's bending frequencies match the exact ones of a free beam, and
%   the flexible rotor weighs what the rigid one does.
p = amb.defaultParameters();
bare = p;
bare.shaft.diameter_m = 0.005;
bare.disks.table(:, 1:3) = 0;
r = amb.flex.finiteElements(bare);
s = bare.shaft;
exact = ([4.73004074, 7.85320462] / s.length_m).^2 * sqrt(bare.flex.youngModulus_Pa * s.diameter_m^2 / 16 / s.density_kgpm3);
assert(max(abs(r.frequency_radps(3:4)' ./ exact - 1)) < 2e-3, 'found %s rad/s, expected %s', mat2str(r.frequency_radps(3:4)', 5), mat2str(exact, 5));
flexible = amb.flex.finiteElements(p);
rigid = amb.model.rotorProperties(p);
assert(abs(flexible.mass / rigid.mass - 1) < 1e-9, 'masses %.4f and %.4f kg', flexible.mass, rigid.mass);
end
