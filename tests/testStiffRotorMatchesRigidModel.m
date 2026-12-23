function testStiffRotorMatchesRigidModel()
%TESTSTIFFROTORMATCHESRIGIDMODEL With a shaft ten thousand times stiffer, the flexible plant's
%   response at full speed equals the rigid plant's from Part 1, gyroscopic coupling included.
parameters = amb.defaultParameters();
parameters.flex.youngModulus_Pa = 1e4 * parameters.flex.youngModulus_Pa;
parameters.flex.bendingModes = 1;
spin = parameters.speed.max_rpm * pi / 30;
flexible = amb.flex.plant(spin, amb.flex.finiteElements(parameters), parameters);
rigid = amb.model.linearPlant(spin, amb.model.rotorProperties(parameters), parameters);
for frequency = [10, 60, 200, 500]
    s = 2i * pi * frequency;
    flexibleResponse = flexible.C * ((s * eye(size(flexible.A, 1)) - flexible.A) \ flexible.B);
    rigidResponse = rigid.C * ((s * eye(16) - rigid.A) \ rigid.B);
    assert(norm(flexibleResponse - rigidResponse) < 2e-3 * norm(rigidResponse), ...
        'responses differ by %.2g at %d Hz', norm(flexibleResponse - rigidResponse) / ...
        norm(rigidResponse), frequency);
end
end
