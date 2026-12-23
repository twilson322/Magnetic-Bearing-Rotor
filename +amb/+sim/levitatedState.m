function [state, controller] = levitatedState(rotor, parameters)
%LEVITATEDSTATE The rotor centered in its bearings at rest, with the control currents that carry its
%   weight and the controller states that hold them. At the center the force is exactly ki times the
%   control current while it stays below the bias current.
controllerTerms = amb.control.controllerTerms(parameters);
current = rotor.operatingCurrent;
state = [zeros(8, 1); current; current];
controller.integrator = -current / controllerTerms.integral;
controller.filter = zeros(4, 1);
controller.buffer = repmat(current, 1, max(controllerTerms.delaySamples, 1));
end
