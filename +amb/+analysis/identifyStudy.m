function study = identifyStudy(parameters)
%IDENTIFYSTUDY How far the shaft's stiffness can be from the model before the controller fails, and
%   finding the actual stiffness and magnet constants from a measured frequency response to redesign
%   it.
rotor = amb.flex.finiteElements(parameters);
designs = amb.flex.schedule(rotor, parameters);
frequencies = logspace(0, 3.6, 250);
study.parameters = parameters;
study.rpm = 0:3000:parameters.speed.max_rpm;
study.modulusFactor = parameters.identify.modulusSweep;
for modulusFactorIndex = 1:numel(study.modulusFactor)
    study.modulusRadius(modulusFactorIndex) = 0;
    study.modulusPeak(modulusFactorIndex) = 0;
    actual = parameters;
    actual.flex.youngModulus_Pa = parameters.flex.youngModulus_Pa * ...
        study.modulusFactor(modulusFactorIndex);
    loop = worstLoop(designs, amb.flex.finiteElements(actual), actual, study.rpm, frequencies);
    study.modulusRadius(modulusFactorIndex) = loop.radius;
    study.modulusPeak(modulusFactorIndex) = loop.peak;
end

identify = parameters.identify;
actual = parameters;
actual.flex.youngModulus_Pa = parameters.flex.youngModulus_Pa * identify.actualModulus;
actual.magnetScale = [identify.actualForceGain, identify.actualNegativeStiffness];
actualRotor = amb.flex.finiteElements(actual);
[response, study.measuredAt_Hz] = amb.flex.measureResponse(amb.flex.scheduled(designs, 0), ...
    actualRotor, actual);
fit = amb.flex.fitRotor(response, study.measuredAt_Hz, parameters);
study.fit = fit;
study.actual = [identify.actualModulus, identify.actualForceGain, identify.actualNegativeStiffness];
study.found = [fit.modulus, fit.forceGain, fit.negativeStiffness];
study.measured = squeeze(abs(response(1, 1, :)))';
corrected = parameters;
corrected.flex.youngModulus_Pa = parameters.flex.youngModulus_Pa * fit.modulus;
corrected.magnetScale = [fit.forceGain, fit.negativeStiffness];
correctedRotor = amb.flex.finiteElements(corrected);
study.curveAt_Hz = logspace(log10(study.measuredAt_Hz(1)), log10(study.measuredAt_Hz(end)), 400);
study.modelCurve = curve(rotor, parameters, study.curveAt_Hz);
study.fittedCurve = curve(correctedRotor, corrected, study.curveAt_Hz);
study.actualBending_Hz = actualRotor.frequency_radps(3:4)' / (2 * pi);
study.foundBending_Hz = correctedRotor.frequency_radps(3:4)' / (2 * pi);
study.before = worstLoop(designs, actualRotor, actual, study.rpm, frequencies);
study.after = worstLoop(amb.flex.schedule(correctedRotor, corrected), actualRotor, actual, ...
    study.rpm, frequencies);
end

function worst = worstLoop(designs, rotor, parameters, rpm, frequencies)
worst = struct('radius', 0, 'peak', 0, 'radiusAtRest', nan, 'stableUpTo_rpm', nan);
for speed = rpm
    spin = speed * pi / 30;
    loop = amb.flex.evaluateLoop(spin, amb.flex.scheduled(designs, spin), rotor, parameters, ...
        frequencies);
    if speed == 0
        worst.radiusAtRest = loop.radius;
    end
    if loop.radius < 1 && worst.radius < 1
        worst.stableUpTo_rpm = speed;
    end
    worst.radius = max(worst.radius, loop.radius);
    worst.peak = max(worst.peak, loop.peak);
end
end

function magnitude = curve(rotor, parameters, frequencies)
sys = amb.flex.plant(0, rotor, parameters);
n = size(sys.A, 1);
magnitude = arrayfun(@(f) abs(sys.C(1, :) * ((2i * pi * f * eye(n) - sys.A) \ sys.B(:, 1))), ...
    frequencies);
end
