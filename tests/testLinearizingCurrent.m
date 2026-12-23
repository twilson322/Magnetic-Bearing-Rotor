function testLinearizingCurrent()
%TESTLINEARIZINGCURRENT The converted current gives exactly the linear model's force on the
%   nonlinear magnets anywhere inside the backup clearance, as long as no coil runs out of current.
parameters = amb.defaultParameters();
rotor = amb.model.rotorProperties(parameters);
displacement = linspace(-1, 1, 21) * 0.8 * parameters.backup.clearance_m;
for channel = 1:4
    for command = [-1, 0, 1]
        wanted = rotor.forceCurrentGain * command + rotor.channelStiffness(channel) * displacement;
        single = rotor;
        single.channelStiffness = rotor.channelStiffness(channel);
        current = amb.model.linearizingCurrent(command, displacement, single, parameters);
        usable = abs(current) < parameters.bearing.biasCurrent_A;
        force = amb.model.magnetForce(displacement, current, rotor, parameters);
        assert(nnz(usable) > 10 && max(abs(force(usable) - wanted(usable))) < 1e-6, ...
            'channel %d, command %d A', channel, command);
    end
end
end
