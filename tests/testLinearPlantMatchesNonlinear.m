function testLinearPlantMatchesNonlinear()
% The linear plant against a central-difference Jacobian of the nonlinear plant at its operating
% point, centered with the magnets carrying the weight, at standstill and at full speed, voltage
% limit off.
parameters = amb.defaultParameters();
rotor = amb.model.rotorProperties(parameters);
operating = amb.sim.levitatedState(rotor, parameters);
options.voltageLimited = false;
options.extraForce = zeros(4, 1);
for spin = [0, rotor.maxSpeed_radps]
    plant = amb.model.linearPlant(spin, rotor, parameters);
    scale = [1e-7 * ones(4, 1); 1e-5 * ones(4, 1); 1e-4 * ones(8, 1)];
    numericA = zeros(16);
    for column = 1:16
        offset = zeros(16, 1);
        offset(column) = scale(column);
        numericA(:, column) = (amb.model.plantDerivative(operating + offset, ...
            rotor.operatingCurrent, spin, 0, 0, rotor, parameters, options) - ...
            amb.model.plantDerivative(operating - offset, rotor.operatingCurrent, spin, 0, 0, ...
            rotor, parameters, options)) / (2 * scale(column));
    end
    numericB = zeros(16, 4);
    for column = 1:4
        offset = zeros(4, 1);
        offset(column) = 1e-4;
        numericB(:, column) = (amb.model.plantDerivative(operating, ...
            rotor.operatingCurrent + offset, spin, 0, 0, rotor, parameters, options) - ...
            amb.model.plantDerivative(operating, rotor.operatingCurrent - offset, spin, 0, 0, ...
            rotor, parameters, options)) / 2e-4;
    end
    relative = max(max(abs(numericA - plant.A))) / max(max(abs(plant.A)));
    assert(relative < 1e-6, 'state matrix differs by %.2e at %.0f rad/s', relative, spin);
    assert(max(max(abs(numericB - plant.B))) / max(max(abs(plant.B))) < 1e-9, ...
        'input matrix differs');
end
end
