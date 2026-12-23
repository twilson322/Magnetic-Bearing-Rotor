function loop = closedLoop(spin, q, p)
%CLOSEDLOOP The sampled closed loop at spin (rad/s): the exactly discretized plant under the digital PID
%   with its computation delay, without current or voltage limits. States are [plant (16); integrators (4);
%   derivative filters (4); delay buffer (4 * delaySamples)]. loop.frequency_Hz and loop.damping hold
%   each eigenvalue's equivalent continuous frequency and damping ratio.
plant = amb.control.discretePlant(spin, q, p);
c = amb.control.controllerTerms(p);
I = eye(4);
C = plant.C;
outputPerSensor = -(c.proportional + c.integral * c.period + c.derivative * c.filterGain);
outputPerIntegrator = -c.integral * I;
outputPerFilter = c.derivative * c.filterGain * I;
nd = c.delaySamples;
n = 24 + 4 * nd;
A = zeros(n);
plantStates = 1:16;
integrators = 17:20;
filters = 21:24;
A(integrators, plantStates) = c.period * C;
A(integrators, integrators) = I;
A(filters, plantStates) = c.filterStep * C;
A(filters, filters) = c.filterPole * I;
output = zeros(4, n);
output(:, plantStates) = outputPerSensor * C;
output(:, integrators) = outputPerIntegrator;
output(:, filters) = outputPerFilter;
A(plantStates, plantStates) = plant.A;
if nd == 0
    A(plantStates, :) = A(plantStates, :) + plant.B * output;
else
    buffer = @(j) 24 + 4 * (j - 1) + (1:4);
    A(buffer(1), :) = output;
    for j = 2:nd
        A(buffer(j), buffer(j - 1)) = I;
    end
    A(plantStates, buffer(nd)) = plant.B;
end
loop.A = A;
z = eig(A);
s = log(z) / c.period;
loop.poles = s;
loop.magnitude = abs(z);
loop.frequency_Hz = abs(s) / (2 * pi);
loop.damping = -real(s) ./ abs(s);
end
