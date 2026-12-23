function testClosedLoopStability()
% Without control the magnets' negative stiffness makes four rigid-body motions unstable; the
% sampled closed loop with its computation delay is stable at every studied speed.
parameters = amb.defaultParameters();
rotor = amb.model.rotorProperties(parameters);
open = amb.control.discretePlant(0, rotor, parameters);
assert(sum(abs(eig(open.A)) > 1 + 1e-9) == 4, ...
    'the uncontrolled rotor should have four unstable motions');
for rpm = parameters.speed.sensitivity_rpm
    loop = amb.control.closedLoop(rpm * pi / 30, rotor, parameters);
    assert(max(loop.magnitude) < 1, 'closed loop unstable at %d rpm', rpm);
end
end
