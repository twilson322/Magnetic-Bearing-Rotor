# High-Speed Flexible Rotor on Active Magnetic Bearings

A 11.1 kg compressor rotor held on two active magnetic bearings from standstill to 30,000 rpm. A 10 kHz digital PID on each bearing axis keeps every loop's peak sensitivity at or below 6.41 dB, inside ISO 14839-3 zone A, and the run-up uses 10% of the ISO 14839-2 zone A vibration limit.

The project is built in three parts, each checked before the next is built on it:

1. **Rigid rotor on magnetic bearings** (done): nonlinear magnet forces, coils with back EMF and an amplifier voltage limit, outboard sensors, backup bearings, a sampled PID with computation delay, the Campbell diagram, lift-off, run-up and the largest sudden load.
2. **Flexible rotor** (done): a finite-element shaft, a multivariable controller scheduled on speed, and unbalance cancellation.
3. **Drop and identification** (done): a full-speed drop onto the backup bearings with backward whirl, lifting off again, and the shaft's stiffness found from injected sines.

Project page: https://whoistristanwilson.com/magnetic-bearing-rotor/

## Parts 2 and 3 Results

- The shaft's first two bending modes are at 321 and 992 Hz, and the running range reaches 500 Hz. Part 1's PID is unstable on the flexible rotor at every speed.
- The scheduled controller's worst peak sensitivity is 7.8 dB (zone A ends at 9.5 dB), with the first bending mode damped at least 18%.
- Unbalance cancellation cuts the rotating bearing force at 30,000 rpm from 105 to 22 N.
- After 150 ms without power at full speed, the rotor is clear of the backup bearings 0.9 ms after the power returns, for friction up to 0.3. At 0.4 it whirls backward into the magnets.
- The controller stays in zone A for a shaft up to 20% softer than modeled. Identification from 45 sines finds the first bending mode within 1%.

## Part 1 Results

- The rotor's equations on plain springs match an independent complex-coordinate quartic to a relative 4 × 10⁻¹⁵ from 0 to 30,000 rpm.
- Closed-loop critical speeds at 6,774 rpm and 10,059 rpm, with every whirl mode damped at least 43%.
- Peak sensitivity at most 6.41 dB at any speed (zone A ends at 9.5 dB), computed from the exactly sampled loop and confirmed by sine injection in the nonlinear simulation.
- Lift-off from the backup bearings in 1.0 ms, within 5 µm of center by 69 ms, with no second touch.
- Run-up to 30,000 rpm with G2.5 unbalance, sensor noise and runout: largest measured displacement 7.8 µm against a zone A limit of 75 µm. The amplifier voltage would run out first, at G28.
- Largest sudden load at the impeller 166 N, set by the coils' current limit. The coils carry 341 N applied slowly.

## Running It

```matlab
cd tests
runAllTests                % 14 tests, about 30 s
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
