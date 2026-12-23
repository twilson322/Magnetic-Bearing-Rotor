function testLinearPlantMatchesNonlinear()
% The linear plant against a central-difference Jacobian of the nonlinear plant at its operating point,
% centered with the magnets carrying the weight, at standstill and at full speed, voltage limit off.
p = amb.defaultParameters();
q = amb.model.rotorProperties(p);
operating = amb.sim.levitatedState(q, p);
options.voltageLimited = false;
options.extraForce = zeros(4, 1);
for spin = [0, q.maxSpeed_radps]
    plant = amb.model.linearPlant(spin, q, p);
    scale = [1e-7 * ones(4, 1); 1e-5 * ones(4, 1); 1e-4 * ones(8, 1)];
    J = zeros(16);
    for k = 1:16
        e = zeros(16, 1);
        e(k) = scale(k);
        J(:, k) = (amb.model.plantDerivative(operating + e, q.operatingCurrent, spin, 0, 0, q, p, options) - amb.model.plantDerivative(operating - e, q.operatingCurrent, spin, 0, 0, q, p, options)) / (2 * scale(k));
    end
    Bn = zeros(16, 4);
    for k = 1:4
        e = zeros(4, 1);
        e(k) = 1e-4;
        Bn(:, k) = (amb.model.plantDerivative(operating, q.operatingCurrent + e, spin, 0, 0, q, p, options) - amb.model.plantDerivative(operating, q.operatingCurrent - e, spin, 0, 0, q, p, options)) / 2e-4;
    end
    relative = max(max(abs(J - plant.A))) / max(max(abs(plant.A)));
    assert(relative < 1e-6, 'state matrix differs by %.2e at %.0f rad/s', relative, spin);
    assert(max(max(abs(Bn - plant.B))) / max(max(abs(plant.B))) < 1e-9, 'input matrix differs');
end
end
