function r = unbalanceResponse(rpm, q, p)
%UNBALANCERESPONSE Steady synchronous response to the unbalance at each speed, linear, per unit of
%   unbalance (kg m). The rotating force U*w^2 at the impeller drives the continuous plant, and the digital
%   controller enters through its frequency response with the sample hold, K(exp(i*w*T)) times
%   (1 - exp(-i*w*T)) / (i*w*T). Returns complex amplitudes at the sensors and bearings ([Ax Ay Bx By])
%   and of the current references, so x(t) = real(X * exp(i*w*t)).
plant = amb.model.linearPlant(0, q, p);
c = amb.control.controllerTerms(p);
n = numel(rpm);
r.rpm = rpm;
r.sensor = zeros(n, 4);
r.bearing = zeros(n, 4);
r.current = zeros(n, 4);
r.voltage = zeros(n, 4);
forceInput = zeros(16, 2);
forceInput(5:8, :) = q.massMatrix \ q.toUnbalance';
for k = 1:n
    w = rpm(k) * pi / 30;
    if w == 0
        continue
    end
    spinning = amb.model.linearPlant(w, q, p);
    s = 1i * w;
    z = exp(s * c.period);
    hold_ = (1 - exp(-s * c.period)) / (s * c.period);
    K = (c.proportional + c.integral * c.period * z / (z - 1) + c.derivative * c.filterGain * (z - 1) / (z - c.filterPole)) * z^(-c.delaySamples) * hold_;
    resolvent = inv(s * eye(16) - spinning.A);
    toSensors = plant.C * resolvent;
    force = w^2 * [1; -1i];
    % x = R*(B*u + E*f), u = -K*C*x  =>  x = (I + R*B*K*C) \ (R*E*f).
    x = (eye(16) + resolvent * spinning.B * K * plant.C) \ (resolvent * forceInput * force);
    r.sensor(k, :) = (plant.C * x).';
    r.bearing(k, :) = (q.toBearings * x(1:4)).';
    r.current(k, :) = (-K * plant.C * x).';
    r.coil(k, :) = x(9:12).';
    r.voltage(k, :) = ((p.coil.resistance_ohm + s * p.coil.inductance_H) * x(9:12) + q.forceCurrentGain * q.toBearings * x(5:8)).';
end
end
