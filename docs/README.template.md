# High-Speed Flexible Rotor on Active Magnetic Bearings

A {massKg} kg compressor rotor held on two active magnetic bearings from standstill to {maxRpm} rpm. A {controlRateKhz} kHz digital PID on each bearing axis keeps every loop's peak sensitivity at or below {worstDb} dB, inside ISO 14839-3 zone A, and the run-up uses {zoneSharePercent}% of the ISO 14839-2 zone A vibration limit.

The project is built in three parts, each checked before the next is built on it:

1. **Rigid rotor on magnetic bearings** (done): nonlinear magnet forces, coils with back EMF and an amplifier voltage limit, outboard sensors, backup bearings, a sampled PID with computation delay, the Campbell diagram, lift-off, run-up and the largest sudden load.
2. **Flexible rotor** (done): a finite-element shaft, a multivariable controller scheduled on speed, and unbalance cancellation.
3. **Drop and identification** (done): a full-speed drop onto the backup bearings with backward whirl, lifting off again, and the shaft's stiffness found from injected sines.

Project page: {siteUrl}

## Parts 2 and 3 Results

- The shaft's first two bending modes are at {bend1Hz} and {bend2Hz} Hz, and the running range reaches {topHz} Hz. Part 1's PID is unstable on the flexible rotor at every speed.
- The scheduled controller's worst peak sensitivity is {flexWorstDb} dB (zone A ends at {zoneALimitDb} dB), with the first bending mode damped at least {bend1Damping}%.
- Unbalance cancellation cuts the rotating bearing force at {maxRpm} rpm from {forcePlain} to {forceCancelled} N.
- After {dropOffMs} ms without power at full speed, the rotor is clear of the backup bearings {dropContactMs} ms after the power returns, for friction up to {frictionSafe}. At {frictionLost} it whirls backward into the magnets.
- The controller stays in zone A for a shaft up to {toleratedSoftening}% softer than modeled. Identification from {measuredPoints} sines finds the first bending mode within 1%.

## Part 1 Results

- The rotor's equations on plain springs match an independent complex-coordinate quartic to a relative {springCheck} from 0 to {maxRpm} rpm.
- Closed-loop critical speeds at {critical1} rpm and {critical2} rpm, with every whirl mode damped at least {minDampingPercent}%.
- Peak sensitivity at most {worstDb} dB at any speed (zone A ends at {zoneALimitDb} dB), computed from the exactly sampled loop and confirmed by sine injection in the nonlinear simulation.
- Lift-off from the backup bearings in {liftoffMs} ms, within {settleBandUm} µm of center by {settleMs} ms, with no second touch.
- Run-up to {maxRpm} rpm with G{grade} unbalance, sensor noise and runout: largest measured displacement {runupMaxUm} µm against a zone A limit of {zoneAUm} µm. The amplifier voltage would run out first, at G{gradeVoltage}.
- Largest sudden load at the impeller {stepN} N, set by the coils' current limit. The coils carry {staticN} N applied slowly.

## Running It

```matlab
cd tests
runAllTests                % {testCount} tests, about {testSeconds} s
cd ..
addpath scripts
runStudy('campbell')
runStudy('sensitivity')
runStudy('lift')
runStudy('runup')          % a few minutes
runStudy('step')           % a few minutes
runStudy('map')
runStudy('flexible')
runStudy('cancel')
runStudy('drop')
runStudy('identify')
```

Then `python3 tools/export_web_data.py <site page folder> <site projects.json>` writes the page's data and this README from `results/`.

## Layout

- `+amb/defaultParameters.m`: every tunable value
- `+amb/+model`: mass properties, the magnet force law, the nonlinear and linear plants, and the spring-rotor whirl check
- `+amb/+control`: the controller's coefficients, the exactly sampled plant, the closed loop and the sensitivity function
- `+amb/+flex`: the finite-element shaft, its controller, unbalance cancellation, the drop and the identification
- `+amb/+sim`: the nonlinear simulation and its starting states
- `+amb/+analysis`: the studies
- `tests`: the automated tests
