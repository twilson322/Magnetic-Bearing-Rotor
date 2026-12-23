function testMagnetForceLaw()
% At the center the force-current gain is the parameter and the negative stiffness follows from it. Past
% the bias current one coil is off, and past the current limit the force stops growing.
p = amb.defaultParameters();
q = amb.model.rotorProperties(p);
di = 1e-6;
du = 1e-9;
gain = (amb.model.magnetForce(0, di, q, p) - amb.model.magnetForce(0, -di, q, p)) / (2 * di);
stiffness = (amb.model.magnetForce(du, 0, q, p) - amb.model.magnetForce(-du, 0, q, p)) / (2 * du);
assert(abs(gain - p.bearing.forceCurrentGain_NpA) / p.bearing.forceCurrentGain_NpA < 1e-9, 'force-current gain %.6g', gain);
assert(abs(stiffness - q.negativeStiffness) / q.negativeStiffness < 1e-6, 'negative stiffness %.6g', stiffness);
i0 = p.bearing.biasCurrent_A;
oneCoil = q.magnetConstant * (i0 + 5)^2 / p.bearing.airGap_m^2;
assert(abs(amb.model.magnetForce(0, 5, q, p) - oneCoil) < 1e-9, 'opposite coil should be off past the bias current');
atLimit = amb.model.magnetForce(0, p.amplifier.maxCurrent_A - i0, q, p);
assert(abs(amb.model.magnetForce(0, 20, q, p) - atLimit) < 1e-9, 'force should stop growing at the current limit');
end
