function [state, controller] = levitatedState(q, p)
%LEVITATEDSTATE The rotor centered in its bearings at rest, with the control currents that carry its
%   weight and the controller states that hold them. At the center the force is exactly ki times the
%   control current while it stays below the bias current.
c = amb.control.controllerTerms(p);
current = q.operatingCurrent;
state = [zeros(8, 1); current; current];
controller.integrator = -current / c.integral;
controller.filter = zeros(4, 1);
controller.buffer = repmat(current, 1, max(c.delaySamples, 1));
end
