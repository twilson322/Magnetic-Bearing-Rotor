function study = flexibleStudy(p)
%FLEXIBLESTUDY The flexible rotor's bending modes, what Part 1's PID does to it, and the scheduled
%   multivariable controller's stability, damping and sensitivity at every speed.
r = amb.flex.finiteElements(p);
study.parameters = p;
study.frequency_Hz = r.frequency_radps' / (2 * pi);
study.nodeZ = r.nodeZ;
study.nodeShape = r.nodeShape;
study.elements = [10, 20, 30, 40, 60];
for k = 1:numel(study.elements)
    q = p;
    q.flex.elements = study.elements(k);
    other = amb.flex.finiteElements(q);
    study.frequencyByElements_Hz(k, :) = other.frequency_radps(3:5)' / (2 * pi);
end
study.rpm = 0:1000:p.speed.max_rpm;
study.testFrequencies_Hz = logspace(0, 3.6, 400);
designs = amb.flex.schedule(r, p);
[~, middle] = min(abs(p.lqg.schedule_rpm - 15000));
single = amb.flex.compensator(designs(middle));
pid = amb.flex.pidController(p);
for n = 1:numel(study.rpm)
    spin = study.rpm(n) * pi / 30;
    old = amb.flex.evaluateLoop(spin, pid, r, p);
    study.pidRadius(n) = old.radius;
    fixed = amb.flex.evaluateLoop(spin, single, r, p);
    study.fixedRadius(n) = fixed.radius;
    new = amb.flex.evaluateLoop(spin, amb.flex.scheduled(designs, spin), r, p, study.testFrequencies_Hz);
    study.radius(n) = new.radius;
    study.peakSensitivity(n) = new.peak;
    s = new.poles;
    hertz = abs(s) / (2 * pi);
    damping = -real(s) ./ abs(s);
    study.bendingDamping(n, :) = [min(damping(hertz > 220 & hertz < 600 & imag(s) > 0)), min(damping(hertz > 700 & hertz < 1300 & imag(s) > 0))];
    uncontrolled = amb.flex.plant(spin, r, p);
    free = eig(uncontrolled.A);
    free = sort(abs(free(imag(free) > 2 * pi * 100))) / (2 * pi);
    study.freeWhirl_Hz(n, :) = free(1:4)';
end
[~, growing] = max(study.pidRadius);
unstable = amb.flex.evaluateLoop(study.rpm(growing) * pi / 30, pid, r, p);
[~, worst] = max(real(unstable.poles));
study.pidGrowth_per_s = real(unstable.poles(worst));
study.pidFrequency_Hz = abs(unstable.poles(worst)) / (2 * pi);
end
