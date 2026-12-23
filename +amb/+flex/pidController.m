function k = pidController(p)
%PIDCONTROLLER Part 1's decentralized PID in the same state-space form as amb.flex.design:
%   command = Cc * x + Dc * y, x = Ac * x + Bc * y, applied one sample later.
c = amb.control.controllerTerms(p);
I = eye(4);
k.Ac = [I, zeros(4); zeros(4), c.filterPole * I];
k.Bc = [c.period * I; c.filterStep * I];
k.Cc = [-c.integral * I, c.derivative * c.filterGain * I];
k.Dc = -(c.proportional + c.integral * c.period + c.derivative * c.filterGain) * I;
k.delayed = true;
end
