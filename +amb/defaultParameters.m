function p = defaultParameters()
%DEFAULTPARAMETERS Every tunable value in the project, in SI units unless the name says otherwise.
%   Part 1 is a rigid rotor on two radial magnetic bearings. Axial positions are measured from the shaft's
%   left end. The rotor's axis is horizontal, with gravity along -y.
p.gravity_mps2 = 9.81;

p.shaft.length_m = 0.6;
p.shaft.diameter_m = 0.04;
p.shaft.density_kgpm3 = 7850;
% Disks: thrust collar, motor rotor and impeller. Columns are mass (kg), polar inertia (kg m^2),
% transverse inertia about the disk's own center (kg m^2) and axial position (m).
p.disks.names = {'Thrust collar', 'Motor rotor', 'Impeller'};
p.disks.table = [0.8, 1.8e-3, 0.9e-3, 0.06; 3.0, 2.4e-3, 3.7e-3, 0.30; 2.0, 6.0e-3, 3.5e-3, 0.56];

% Radial bearings A and B, each with one differential electromagnet pair per axis, and their
% displacement sensors outboard of them.
p.bearing.position_m = [0.12, 0.46];
p.sensor.position_m = [0.08, 0.50];
p.bearing.airGap_m = 0.5e-3;
p.bearing.biasCurrent_A = 3;
p.bearing.forceCurrentGain_NpA = 60;
p.coil.inductance_H = 0.01;
p.coil.resistance_ohm = 1.0;
p.coil.eddyLag_s = 1e-4;
p.amplifier.maxVoltage_V = 150;
% Each coil carries the bias plus or minus the control current, clipped at zero and at maxCurrent_A,
% which caps the control current at maxCurrent_A - biasCurrent_A.
p.amplifier.maxCurrent_A = 10;
% The amplifier closes a proportional current loop with this bandwidth before its voltage limit.
p.amplifier.currentBandwidth_Hz = 2000;
p.sensor.noise_m = 0.5e-6;
p.sensor.runout_m = 2e-6;
p.backup.clearance_m = 0.25e-3;
p.backup.stiffness_Npm = 1e8;
p.backup.damping_Nspm = 2e3;

% Decentralized PID per sensor axis, sampled at rate_Hz with delaySamples of computation delay. Gains
% are in A per m of sensor displacement.
p.control.rate_Hz = 10000;
p.control.delaySamples = 1;
p.control.proportional_Apm = 4.0e4;
p.control.derivative_Aspm = 60;
p.control.integral_Apms = 8e5;
p.control.derivativeFilter_Hz = 800;

% Unbalance: ISO 1940 grade G2.5, eccentricity times maximum spin speed, placed at the impeller.
p.unbalance.grade_mps = 2.5e-3;
p.unbalance.position_m = 0.56;
p.speed.max_rpm = 30000;
p.speed.campbell_rpm = 0:250:30000;
p.speed.sensitivity_rpm = 0:2500:30000;

p.sim.step_s = 2.5e-5;
p.sim.liftDuration_s = 0.4;
p.sim.runupDuration_s = 4;
p.sim.seed = 7;
p.iso.zoneALimit = 0.3;
p.study.settleBand_m = 5e-6;
p.study.stepDuration_s = 0.15;
p.study.stepSearchMax_N = 2000;
p.study.stepTolerance_N = 2;
% The first tuning, which minimized the sensitivity peak alone, kept for comparison.
p.study.firstTuning = struct('proportional_Apm', 2.0e4, 'derivative_Aspm', 50, 'derivativeFilter_Hz', 1500);
p.study.noiseDuration_s = 0.5;
p.study.mapProportional_Apm = linspace(4e3, 5e4, 24);
p.study.mapDerivative_Aspm = 5:5:120;

% Flexible rotor: Timoshenko beam elements of equal length, with the disks as rigid masses on their nodes.
p.flex.youngModulus_Pa = 2.0e11;
p.flex.poissonRatio = 0.3;
p.flex.elements = 30;
p.flex.bendingModes = 4;
p.flex.modalDamping = 0.002;

% Multivariable controller: LQR gains and a Kalman filter on the flexible model, designed at every speed
% in schedule_rpm and interpolated in between. Weights are reference sizes of what each term should allow.
p.lqg.schedule_rpm = 0:3000:30000;
p.lqg.designModes = 3;
p.lqg.displacementReference_m = 25e-6;
% Bending speed is in modal units, m/s times the square root of a modal mass of 1 kg.
p.lqg.bendingSpeedReference = 0.01;
p.lqg.currentReference_A = 1;
p.lqg.integralReference_ms = 1e-6;
p.lqg.forceNoise_N = 30;
p.lqg.bendingForceNoise_N = 60;
p.lqg.sensorNoise_m = 1e-6;

% Unbalance cancellation: a current at spin frequency, adapted from the measured vibration at that
% frequency. currentWeight_mpA trades the sensors' vibration against the current it takes.
p.cancel.rate_per_s = 8;
p.cancel.filter_Hz = 5;
p.cancel.currentWeight_mpA = 2e-6;
p.cancel.minimum_rpm = 3000;
p.cancel.runup_s = 10;
p.cancel.speeds_rpm = 1000:250:30000;

% Power loss at full speed: the magnets go dead, the rotor falls on its backup bearings, and the power
% returns after offTime_s. The friction sweep covers rolling-element backup bearings, whose races spin up
% with the shaft, to a plain dry bushing.
p.drop.offTime_s = 0.15;
p.drop.liftTime_s = 0.03;
p.drop.duration_s = 0.35;
p.drop.step_s = 1e-5;
% Moments at which the power returns, spread over one turn, to test that the lift does not depend on luck.
p.drop.phases = 6;
p.drop.friction = 0.05;
p.drop.frictionSweep = [0.02, 0.05, 0.1, 0.15, 0.2, 0.3];
p.drop.backupStiffness_Npm = 3e7;
p.drop.backupDamping_Nspm = 6e3;

% Identification: sines injected into bearings A and B in one plane with the rotor levitated and still.
% The rotor being identified differs from the model by these factors.
p.identify.actualModulus = 0.70;
p.identify.modulusSweep = 0.6:0.05:1.4;
p.identify.actualForceGain = 0.93;
p.identify.actualNegativeStiffness = 1.12;
p.identify.frequencies_Hz = [logspace(log10(15), log10(220), 14), 230:12:360, logspace(log10(380), log10(800), 8), 820:25:1100];
p.identify.amplitude_A = 1;
p.identify.settle_s = 0.15;
p.identify.measure_s = 0.5;
end
