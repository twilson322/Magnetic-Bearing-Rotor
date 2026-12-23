function c = controllerTerms(p)
%CONTROLLERTERMS The digital PID's coefficients as the simulation and the linear analysis both use them.
%   At each sample the integrator adds period * y, the derivative filter state moves toward y by
%   filterStep of the remaining distance, and the output is
%   v = -(Kp*y + Ki*integrator + Kd*filterGain*(y - filterState)), applied delaySamples samples later.
%   filterGain = filterStep / period makes the derivative term equal Kd*dy/dt at low frequency.
c.period = 1 / p.control.rate_Hz;
c.proportional = p.control.proportional_Apm;
c.integral = p.control.integral_Apms;
c.derivative = p.control.derivative_Aspm;
c.filterPole = exp(-2 * pi * p.control.derivativeFilter_Hz * c.period);
c.filterStep = 1 - c.filterPole;
c.filterGain = c.filterStep / c.period;
c.delaySamples = p.control.delaySamples;
c.maxCurrent = p.amplifier.maxCurrent_A - p.bearing.biasCurrent_A;
end
