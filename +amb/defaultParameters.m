function parameters = defaultParameters()
%DEFAULTPARAMETERS Every tunable value in the project, in SI units unless the name says otherwise.
%   Part 1 is a rigid rotor on two radial magnetic bearings. Axial positions are measured from the
%   shaft's left end. The rotor's axis is horizontal, with gravity along -y.
parameters.gravity_mps2 = 9.81;

parameters.shaft.length_m = 0.6;
parameters.shaft.diameter_m = 0.04;
parameters.shaft.density_kgpm3 = 7850;
% Disks: thrust collar, motor rotor and impeller. Columns are mass (kg), polar inertia (kg m^2),
% transverse inertia about the disk's own center (kg m^2) and axial position (m).
parameters.disks.names = {'Thrust collar', 'Motor rotor', 'Impeller'};
% The numbers come from the CAD. The impeller includes the plate and the screw that hold it.
parameters.disks.table = [0.802, 1.80e-3, 0.907e-3, 0.060;
    3.001, 2.40e-3, 6.98e-3, 0.300;
    1.427, 2.52e-3, 1.83e-3, 0.5555];

% Radial bearings A and B, each with one differential electromagnet pair per axis, and their
% displacement sensors outboard of them.
parameters.bearing.position_m = [0.12, 0.46];
parameters.sensor.position_m = [0.08, 0.50];
parameters.bearing.airGap_m = 0.5e-3;
parameters.bearing.biasCurrent_A = 3;
parameters.bearing.forceCurrentGain_NpA = 60;
parameters.coil.inductance_H = 0.01;
parameters.coil.resistance_ohm = 1.0;
parameters.coil.eddyLag_s = 1e-4;
parameters.amplifier.maxVoltage_V = 150;
% Each coil carries the bias plus or minus the control current, clipped at zero and at maxCurrent_A,
% which caps the control current at maxCurrent_A - biasCurrent_A.
parameters.amplifier.maxCurrent_A = 10;
% The amplifier closes a proportional current loop with this bandwidth before its voltage limit.
parameters.amplifier.currentBandwidth_Hz = 2000;
parameters.sensor.noise_m = 0.5e-6;
parameters.sensor.runout_m = 2e-6;
parameters.backup.clearance_m = 0.25e-3;
parameters.backup.stiffness_Npm = 1e8;
parameters.backup.damping_Nspm = 2e3;

% Decentralized PID per sensor axis, sampled at rate_Hz with delaySamples of computation delay.
% Gains are in A per m of sensor displacement.
parameters.control.rate_Hz = 10000;
parameters.control.delaySamples = 1;
parameters.control.proportional_Apm = 4.0e4;
parameters.control.derivative_Aspm = 60;
parameters.control.integral_Apms = 8e5;
parameters.control.derivativeFilter_Hz = 800;

% Unbalance: ISO 1940 grade G2.5, eccentricity times maximum spin speed, placed at the impeller.
parameters.unbalance.grade_mps = 2.5e-3;
parameters.unbalance.position_m = 0.5555;
parameters.speed.max_rpm = 30000;
parameters.speed.campbell_rpm = 0:250:30000;
parameters.speed.sensitivity_rpm = 0:2500:30000;

parameters.sim.step_s = 2.5e-5;
parameters.sim.liftDuration_s = 0.4;
parameters.sim.runupDuration_s = 4;
parameters.sim.seed = 7;
parameters.iso.zoneALimit = 0.3;
parameters.study.settleBand_m = 5e-6;
parameters.study.stepDuration_s = 0.15;
parameters.study.stepSearchMax_N = 2000;
parameters.study.stepTolerance_N = 2;
% The first tuning, which minimized the sensitivity peak alone, kept for comparison.
parameters.study.firstTuning = struct('proportional_Apm', 2.0e4, 'derivative_Aspm', 50, ...
    'derivativeFilter_Hz', 1500);
parameters.study.noiseDuration_s = 0.5;
parameters.study.mapProportional_Apm = linspace(4e3, 5e4, 24);
parameters.study.mapDerivative_Aspm = 5:5:120;

% Flexible rotor: Timoshenko beam elements of equal length, with the disks as rigid masses on their
% nodes.
parameters.flex.youngModulus_Pa = 2.0e11;
parameters.flex.poissonRatio = 0.3;
parameters.flex.elements = 30;
parameters.flex.bendingModes = 4;
parameters.flex.modalDamping = 0.002;

% Multivariable controller: LQR gains and a Kalman filter on the flexible model, designed at every
% speed in schedule_rpm and interpolated in between. Weights are reference sizes of what each term
% should allow.
parameters.lqg.schedule_rpm = 0:3000:30000;
parameters.lqg.designModes = 3;
parameters.lqg.displacementReference_m = 25e-6;
% Bending speed is in modal units, m/s times the square root of a modal mass of 1 kg.
parameters.lqg.bendingSpeedReference = 0.01;
parameters.lqg.currentReference_A = 1;
parameters.lqg.integralReference_ms = 1e-6;
parameters.lqg.forceNoise_N = 30;
parameters.lqg.bendingForceNoise_N = 60;
parameters.lqg.sensorNoise_m = 1e-6;

% Unbalance cancellation: a current at spin frequency, adapted from the measured vibration at that
% frequency. currentWeight_mpA trades the sensors' vibration against the current it takes.
parameters.cancel.rate_per_s = 8;
parameters.cancel.filter_Hz = 5;
parameters.cancel.currentWeight_mpA = 2e-6;
parameters.cancel.minimum_rpm = 3000;
parameters.cancel.runup_s = 10;
parameters.cancel.speeds_rpm = 1000:250:30000;

% Power loss at full speed: the magnets go dead, the rotor falls on its backup bearings, and the
% power returns after offTime_s. The friction sweep covers rolling-element backup bearings, whose
% races spin up with the shaft, to a plain dry bushing.
parameters.drop.offTime_s = 0.15;
parameters.drop.liftTime_s = 0.03;
parameters.drop.duration_s = 0.35;
parameters.drop.step_s = 1e-5;
% Moments at which the power returns, spread over one turn, to test that the lift does not depend on
% luck.
parameters.drop.phases = 6;
parameters.drop.friction = 0.05;
parameters.drop.frictionSweep = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5];
parameters.drop.backupStiffness_Npm = 3e7;
parameters.drop.backupDamping_Nspm = 6e3;

% Identification: sines injected into bearings A and B in one plane with the rotor levitated and
% still. The rotor being identified differs from the model by these factors.
parameters.identify.actualModulus = 0.69;
parameters.identify.modulusSweep = 0.6:0.05:1.4;
parameters.identify.actualForceGain = 0.93;
parameters.identify.actualNegativeStiffness = 1.12;
parameters.identify.frequencies_Hz = [logspace(log10(15), log10(220), 14), 230:12:360, ...
    logspace(log10(380), log10(800), 8), 820:25:1100];
parameters.identify.amplitude_A = 1;
parameters.identify.settle_s = 0.15;
parameters.identify.measure_s = 0.5;
end
