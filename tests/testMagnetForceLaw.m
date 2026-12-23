function testMagnetForceLaw()
% At the center the force-current gain is the parameter and the negative stiffness follows from it.
% Past the bias current one coil is off, and past the current limit the force stops growing.
parameters = amb.defaultParameters();
rotor = amb.model.rotorProperties(parameters);
currentStep = 1e-6;
positionStep = 1e-9;
gain = (amb.model.magnetForce(0, currentStep, rotor, parameters) - ...
    amb.model.magnetForce(0, -currentStep, rotor, parameters)) / (2 * currentStep);
stiffness = (amb.model.magnetForce(positionStep, 0, rotor, parameters) - ...
    amb.model.magnetForce(-positionStep, 0, rotor, parameters)) / (2 * positionStep);
assert(abs(gain - parameters.bearing.forceCurrentGain_NpA) / ...
    parameters.bearing.forceCurrentGain_NpA < 1e-9, 'force-current gain %.6g', gain);
assert(abs(stiffness - rotor.negativeStiffness) / rotor.negativeStiffness < 1e-6, ...
    'negative stiffness %.6g', stiffness);
biasCurrent = parameters.bearing.biasCurrent_A;
oneCoil = rotor.magnetConstant * (biasCurrent + 5)^2 / parameters.bearing.airGap_m^2;
assert(abs(amb.model.magnetForce(0, 5, rotor, parameters) - oneCoil) < 1e-9, ...
    'opposite coil should be off past the bias current');
atLimit = amb.model.magnetForce(0, parameters.amplifier.maxCurrent_A - biasCurrent, rotor, ...
    parameters);
assert(abs(amb.model.magnetForce(0, 20, rotor, parameters) - atLimit) < 1e-9, ...
    'force should stop growing at the current limit');
end
