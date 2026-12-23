function testLiftOff()
% From rest on the backup bearings the rotor lifts to center without touching them again.
parameters = amb.defaultParameters();
rotor = amb.analysis.liftStudy(parameters);
assert(~rotor.touchesAgain, 'the rotor touched the backup bearings after lifting');
assert(rotor.settle_s < 0.1, 'the rotor took %.3f s to settle', rotor.settle_s);
assert(rotor.overshoot_m < parameters.backup.clearance_m, ...
    'overshoot reached the upper backup clearance');
end
