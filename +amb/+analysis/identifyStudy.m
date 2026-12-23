function study = identifyStudy(p)
%IDENTIFYSTUDY How far the shaft's stiffness can be from the model before the controller fails, and
%   finding the actual stiffness and magnet constants from a measured frequency response to redesign it.
r = amb.flex.finiteElements(p);
designs = amb.flex.schedule(r, p);
frequencies = logspace(0, 3.6, 250);
study.parameters = p;
study.rpm = 0:3000:p.speed.max_rpm;
study.modulusFactor = p.identify.modulusSweep;
for k = 1:numel(study.modulusFactor)
    study.modulusRadius(k) = 0;
    study.modulusPeak(k) = 0;
    actual = p;
    actual.flex.youngModulus_Pa = p.flex.youngModulus_Pa * study.modulusFactor(k);
    loop = worstLoop(designs, amb.flex.finiteElements(actual), actual, study.rpm, frequencies);
    study.modulusRadius(k) = loop.radius;
    study.modulusPeak(k) = loop.peak;
end

c = p.identify;
actual = p;
actual.flex.youngModulus_Pa = p.flex.youngModulus_Pa * c.actualModulus;
actual.magnetScale = [c.actualForceGain, c.actualNegativeStiffness];
actualRotor = amb.flex.finiteElements(actual);
[response, study.measuredAt_Hz] = amb.flex.measureResponse(amb.flex.scheduled(designs, 0), actualRotor, actual);
fit = amb.flex.fitRotor(response, study.measuredAt_Hz, p);
study.fit = fit;
study.actual = [c.actualModulus, c.actualForceGain, c.actualNegativeStiffness];
study.found = [fit.modulus, fit.forceGain, fit.negativeStiffness];
study.measured = squeeze(abs(response(1, 1, :)))';
corrected = p;
corrected.flex.youngModulus_Pa = p.flex.youngModulus_Pa * fit.modulus;
corrected.magnetScale = [fit.forceGain, fit.negativeStiffness];
correctedRotor = amb.flex.finiteElements(corrected);
study.curveAt_Hz = logspace(log10(study.measuredAt_Hz(1)), log10(study.measuredAt_Hz(end)), 400);
study.modelCurve = curve(r, p, study.curveAt_Hz);
study.fittedCurve = curve(correctedRotor, corrected, study.curveAt_Hz);
study.actualBending_Hz = actualRotor.frequency_radps(3:4)' / (2 * pi);
study.foundBending_Hz = correctedRotor.frequency_radps(3:4)' / (2 * pi);
study.before = worstLoop(designs, actualRotor, actual, study.rpm, frequencies);
study.after = worstLoop(amb.flex.schedule(correctedRotor, corrected), actualRotor, actual, study.rpm, frequencies);
end

function worst = worstLoop(designs, r, p, rpm, frequencies)
worst = struct('radius', 0, 'peak', 0, 'radiusAtRest', nan, 'stableUpTo_rpm', nan);
for speed = rpm
    spin = speed * pi / 30;
    loop = amb.flex.evaluateLoop(spin, amb.flex.scheduled(designs, spin), r, p, frequencies);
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

function magnitude = curve(r, p, frequencies)
sys = amb.flex.plant(0, r, p);
n = size(sys.A, 1);
magnitude = arrayfun(@(f) abs(sys.C(1, :) * ((2i * pi * f * eye(n) - sys.A) \ sys.B(:, 1))), frequencies);
end
