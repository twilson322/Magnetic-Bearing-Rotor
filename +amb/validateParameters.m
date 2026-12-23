function validateParameters(p)
%VALIDATEPARAMETERS Rejects values that would make the model meaningless, naming the parameter.
check(p.shaft.length_m > 0 && p.shaft.diameter_m > 0 && p.shaft.density_kgpm3 > 0, 'shaft.length_m, shaft.diameter_m and shaft.density_kgpm3 must be positive');
check(all(all(p.disks.table(:, 1:3) > 0)), 'disks.table masses and inertias must be positive');
check(all(p.disks.table(:, 4) >= 0 & p.disks.table(:, 4) <= p.shaft.length_m), 'disks.table positions must lie on the shaft');
check(numel(p.bearing.position_m) == 2 && diff(p.bearing.position_m) > 0, 'bearing.position_m must hold two increasing positions');
check(numel(p.sensor.position_m) == 2 && all(p.sensor.position_m >= 0 & p.sensor.position_m <= p.shaft.length_m), 'sensor.position_m must hold two positions on the shaft');
check(p.bearing.airGap_m > p.backup.clearance_m && p.backup.clearance_m > 0, 'backup.clearance_m must be positive and smaller than bearing.airGap_m');
check(p.bearing.biasCurrent_A > 0 && p.bearing.forceCurrentGain_NpA > 0, 'bearing.biasCurrent_A and bearing.forceCurrentGain_NpA must be positive');
check(p.coil.inductance_H > 0 && p.coil.resistance_ohm >= 0 && p.coil.eddyLag_s >= 0, 'coil.inductance_H must be positive and coil.resistance_ohm and coil.eddyLag_s non-negative');
check(p.amplifier.maxVoltage_V > 0 && p.amplifier.maxCurrent_A > p.bearing.biasCurrent_A, 'amplifier.maxVoltage_V must be positive and amplifier.maxCurrent_A above the bias current');
check(p.control.rate_Hz > 0 && p.control.delaySamples >= 0, 'control.rate_Hz must be positive and control.delaySamples non-negative');
check(p.sim.step_s * p.control.rate_Hz <= 1 && abs(round(1 / (p.sim.step_s * p.control.rate_Hz)) - 1 / (p.sim.step_s * p.control.rate_Hz)) < 1e-9, 'sim.step_s must divide the control period');
check(p.speed.max_rpm > 0, 'speed.max_rpm must be positive');
end

function check(condition, message)
if ~condition
    error('amb:invalidParameter', '%s', message);
end
end
