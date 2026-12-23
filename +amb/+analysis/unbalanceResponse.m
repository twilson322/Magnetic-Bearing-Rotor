function result = unbalanceResponse(rpm, rotor, parameters)
%UNBALANCERESPONSE Steady synchronous response to the unbalance at each speed, linear, per unit of
%   unbalance (kg m). The rotating force U*w^2 at the impeller drives the continuous plant, and the
%   digital controller enters through its frequency response with the sample hold, K(exp(i*w*T))
%   times (1 - exp(-i*w*T)) / (i*w*T). Returns complex amplitudes at the sensors and bearings ([Ax
%   Ay Bx By]) and of the current references, so x(t) = real(X * exp(i*w*t)).
plant = amb.model.linearPlant(0, rotor, parameters);
controllerTerms = amb.control.controllerTerms(parameters);
n = numel(rpm);
result.rpm = rpm;
result.sensor = zeros(n, 4);
result.bearing = zeros(n, 4);
result.current = zeros(n, 4);
result.voltage = zeros(n, 4);
forceInput = zeros(16, 2);
forceInput(5:8, :) = rotor.massMatrix \ rotor.toUnbalance';
for k = 1:n
    spin_radps = rpm(k) * pi / 30;
    if spin_radps == 0
        continue
    end
    spinning = amb.model.linearPlant(spin_radps, rotor, parameters);
    s = 1i * spin_radps;
    z = exp(s * controllerTerms.period);
    hold_ = (1 - exp(-s * controllerTerms.period)) / (s * controllerTerms.period);
    K = (controllerTerms.proportional + controllerTerms.integral * controllerTerms.period * z / ...
        (z - 1) + controllerTerms.derivative * controllerTerms.filterGain * (z - 1) / ...
        (z - controllerTerms.filterPole)) * z^(-controllerTerms.delaySamples) * hold_;
    resolvent = inv(s * eye(16) - spinning.A);
    toSensors = plant.C * resolvent;
    force = spin_radps^2 * [1; -1i];
    % x = R*(B*u + E*f), u = -K*C*x  =>  x = (I + R*B*K*C) \ (R*E*f).
    x = (eye(16) + resolvent * spinning.B * K * plant.C) \ (resolvent * forceInput * force);
    result.sensor(k, :) = (plant.C * x).';
    result.bearing(k, :) = (rotor.toBearings * x(1:4)).';
    result.current(k, :) = (-K * plant.C * x).';
    result.coil(k, :) = x(9:12).';
    result.voltage(k, ...
        :) = ((parameters.coil.resistance_ohm + s * parameters.coil.inductance_H) * x(9:12) + ...
        rotor.forceCurrentGain * rotor.toBearings * x(5:8)).';
end
end
