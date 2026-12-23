function testStiffRotorMatchesRigidModel()
%TESTSTIFFROTORMATCHESRIGIDMODEL With a shaft ten thousand times stiffer, the flexible plant's response at
%   full speed equals the rigid plant's from Part 1, gyroscopic coupling included.
p = amb.defaultParameters();
p.flex.youngModulus_Pa = 1e4 * p.flex.youngModulus_Pa;
p.flex.bendingModes = 1;
spin = p.speed.max_rpm * pi / 30;
flexible = amb.flex.plant(spin, amb.flex.finiteElements(p), p);
rigid = amb.model.linearPlant(spin, amb.model.rotorProperties(p), p);
for frequency = [10, 60, 200, 500]
    s = 2i * pi * frequency;
    G1 = flexible.C * ((s * eye(size(flexible.A, 1)) - flexible.A) \ flexible.B);
    G2 = rigid.C * ((s * eye(16) - rigid.A) \ rigid.B);
    assert(norm(G1 - G2) < 2e-3 * norm(G2), 'responses differ by %.2g at %d Hz', norm(G1 - G2) / norm(G2), frequency);
end
end
