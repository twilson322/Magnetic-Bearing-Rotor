function testLiftOff()
% From rest on the backup bearings the rotor lifts to center without touching them again.
p = amb.defaultParameters();
r = amb.analysis.liftStudy(p);
assert(~r.touchesAgain, 'the rotor touched the backup bearings after lifting');
assert(r.settle_s < 0.1, 'the rotor took %.3f s to settle', r.settle_s);
assert(r.overshoot_m < p.backup.clearance_m, 'overshoot reached the upper backup clearance');
end
