function study = flexibleStudy(parameters)
%FLEXIBLESTUDY The flexible rotor's bending modes, what Part 1's PID does to it, and the scheduled
%   multivariable controller's stability, damping and sensitivity at every speed.
result = amb.flex.finiteElements(parameters);
study.parameters = parameters;
study.frequency_Hz = result.frequency_radps' / (2 * pi);
study.nodeZ = result.nodeZ;
study.nodeShape = result.nodeShape;
study.elements = [10, 20, 30, 40, 60];
for elementIndex = 1:numel(study.elements)
    variant = parameters;
    variant.flex.elements = study.elements(elementIndex);
    other = amb.flex.finiteElements(variant);
    study.frequencyByElements_Hz(elementIndex, :) = other.frequency_radps(3:5)' / (2 * pi);
end
study.rpm = 0:1000:parameters.speed.max_rpm;
study.testFrequencies_Hz = logspace(0, 3.6, 400);
designs = amb.flex.schedule(result, parameters);
[~, middle] = min(abs(parameters.lqg.schedule_rpm - 15000));
single = amb.flex.compensator(designs(middle));
pid = amb.flex.pidController(parameters);
for rpmIndex = 1:numel(study.rpm)
    spin = study.rpm(rpmIndex) * pi / 30;
    old = amb.flex.evaluateLoop(spin, pid, result, parameters);
    study.pidRadius(rpmIndex) = old.radius;
    fixed = amb.flex.evaluateLoop(spin, single, result, parameters);
    study.fixedRadius(rpmIndex) = fixed.radius;
    new = amb.flex.evaluateLoop(spin, amb.flex.scheduled(designs, spin), result, parameters, ...
        study.testFrequencies_Hz);
    study.radius(rpmIndex) = new.radius;
    study.peakSensitivity(rpmIndex) = new.peak;
    poles = new.poles;
    hertz = abs(poles) / (2 * pi);
    damping = -real(poles) ./ abs(poles);
    study.bendingDamping(rpmIndex, ...
        :) = [min(damping(hertz > 220 & hertz < 600 & imag(poles) > 0)), ...
        min(damping(hertz > 700 & hertz < 1300 & imag(poles) > 0))];
    uncontrolled = amb.flex.plant(spin, result, parameters);
    free = eig(uncontrolled.A);
    free = sort(abs(free(imag(free) > 2 * pi * 100))) / (2 * pi);
    study.freeWhirl_Hz(rpmIndex, :) = free(1:4)';
end
[~, growing] = max(study.pidRadius);
unstable = amb.flex.evaluateLoop(study.rpm(growing) * pi / 30, pid, result, parameters);
[~, worst] = max(real(unstable.poles));
study.pidGrowth_per_s = real(unstable.poles(worst));
study.pidFrequency_Hz = abs(unstable.poles(worst)) / (2 * pi);
end
