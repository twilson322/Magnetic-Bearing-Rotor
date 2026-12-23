function loop = closedLoop(spin, rotor, parameters)
%CLOSEDLOOP The sampled closed loop at spin (rad/s): the exactly discretized plant under the digital
%   PID with its computation delay, without current or voltage limits. States are [plant (16);
%   integrators (4); derivative filters (4); delay buffer (4 * delaySamples)]. loop.frequency_Hz and
%   loop.damping hold each eigenvalue's equivalent continuous frequency and damping ratio.
plant = amb.control.discretePlant(spin, rotor, parameters);
controllerTerms = amb.control.controllerTerms(parameters);
I = eye(4);
C = plant.C;
outputPerSensor = -(controllerTerms.proportional + ...
    controllerTerms.integral * controllerTerms.period + ...
    controllerTerms.derivative * controllerTerms.filterGain);
outputPerIntegrator = -controllerTerms.integral * I;
outputPerFilter = controllerTerms.derivative * controllerTerms.filterGain * I;
delaySamples = controllerTerms.delaySamples;
n = 24 + 4 * delaySamples;
A = zeros(n);
plantStates = 1:16;
integrators = 17:20;
filters = 21:24;
A(integrators, plantStates) = controllerTerms.period * C;
A(integrators, integrators) = I;
A(filters, plantStates) = controllerTerms.filterStep * C;
A(filters, filters) = controllerTerms.filterPole * I;
output = zeros(4, n);
output(:, plantStates) = outputPerSensor * C;
output(:, integrators) = outputPerIntegrator;
output(:, filters) = outputPerFilter;
A(plantStates, plantStates) = plant.A;
if delaySamples == 0
    A(plantStates, :) = A(plantStates, :) + plant.B * output;
else
    buffer = @(delay) 24 + 4 * (delay - 1) + (1:4);
    A(buffer(1), :) = output;
    for delay = 2:delaySamples
        A(buffer(delay), buffer(delay - 1)) = I;
    end
    A(plantStates, buffer(delaySamples)) = plant.B;
end
loop.A = A;
z = eig(A);
s = log(z) / controllerTerms.period;
loop.poles = s;
loop.magnitude = abs(z);
loop.frequency_Hz = abs(s) / (2 * pi);
loop.damping = -real(s) ./ abs(s);
end
