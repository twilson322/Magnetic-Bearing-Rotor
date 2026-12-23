function controller = pidController(parameters)
%PIDCONTROLLER Part 1's decentralized PID in the same state-space form as amb.flex.design:
%   command = Cc * x + Dc * y, x = Ac * x + Bc * y, applied one sample later.
controllerTerms = amb.control.controllerTerms(parameters);
I = eye(4);
controller.Ac = [I, zeros(4); zeros(4), controllerTerms.filterPole * I];
controller.Bc = [controllerTerms.period * I; controllerTerms.filterStep * I];
controller.Cc = [-controllerTerms.integral * I, ...
    controllerTerms.derivative * controllerTerms.filterGain * I];
controller.Dc = -(controllerTerms.proportional + ...
    controllerTerms.integral * controllerTerms.period + ...
    controllerTerms.derivative * controllerTerms.filterGain) * I;
controller.delayed = true;
end
