function terms = controllerTerms(parameters)
%CONTROLLERTERMS The digital PID's coefficients as the simulation and the linear analysis both use
%   them. At each sample the integrator adds period * y, the derivative filter state moves toward y
%   by filterStep of the remaining distance, and the output is v = -(Kp*y + Ki*integrator +
%   Kd*filterGain*(y - filterState)), applied delaySamples samples later. filterGain = filterStep /
%   period makes the derivative term equal Kd*dy/dt at low frequency.
terms.period = 1 / parameters.control.rate_Hz;
terms.proportional = parameters.control.proportional_Apm;
terms.integral = parameters.control.integral_Apms;
terms.derivative = parameters.control.derivative_Aspm;
terms.filterPole = exp(-2 * pi * parameters.control.derivativeFilter_Hz * terms.period);
terms.filterStep = 1 - terms.filterPole;
terms.filterGain = terms.filterStep / terms.period;
terms.delaySamples = parameters.control.delaySamples;
terms.maxCurrent = parameters.amplifier.maxCurrent_A - parameters.bearing.biasCurrent_A;
end
