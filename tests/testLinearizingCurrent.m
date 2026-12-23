function testLinearizingCurrent()
%TESTLINEARIZINGCURRENT The converted current gives exactly the linear model's force on the nonlinear
%   magnets anywhere inside the backup clearance, as long as no coil runs out of current.
p = amb.defaultParameters();
q = amb.model.rotorProperties(p);
x = linspace(-1, 1, 21) * 0.8 * p.backup.clearance_m;
for channel = 1:4
    for command = [-1, 0, 1]
        wanted = q.forceCurrentGain * command + q.channelStiffness(channel) * x;
        single = q;
        single.channelStiffness = q.channelStiffness(channel);
        current = amb.model.linearizingCurrent(command, x, single, p);
        usable = abs(current) < p.bearing.biasCurrent_A;
        force = amb.model.magnetForce(x, current, q, p);
        assert(nnz(usable) > 10 && max(abs(force(usable) - wanted(usable))) < 1e-6, 'channel %d, command %d A', channel, command);
    end
end
end
