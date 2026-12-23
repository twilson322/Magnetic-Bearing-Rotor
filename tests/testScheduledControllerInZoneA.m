function testScheduledControllerInZoneA()
%TESTSCHEDULEDCONTROLLERINZONEA The scheduled controller keeps the flexible rotor stable with its peak
%   sensitivity inside ISO 14839-3 zone A (9.5 dB), also between design speeds, and Part 1's PID does not.
p = amb.defaultParameters();
r = amb.flex.finiteElements(p);
designs = amb.flex.schedule(r, p);
frequencies = logspace(0, 3.6, 250);
for rpm = [0, 10500, 18400, 30000]
    spin = rpm * pi / 30;
    loop = amb.flex.evaluateLoop(spin, amb.flex.scheduled(designs, spin), r, p, frequencies);
    assert(loop.radius < 1 && loop.peak < 10^(9.5 / 20), 'at %d rpm the radius is %.4f and the peak %.1f dB', rpm, loop.radius, 20 * log10(loop.peak));
end
old = amb.flex.evaluateLoop(0, amb.flex.pidController(p), r, p);
assert(old.radius > 1, 'Part 1''s PID should not hold the flexible rotor');
end
