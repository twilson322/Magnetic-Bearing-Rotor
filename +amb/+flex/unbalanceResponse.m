function out = unbalanceResponse(spin, controller, r, p, cancel)
%UNBALANCERESPONSE Steady vibration at spin (rad/s) from the ISO G2.5 unbalance at the impeller, as complex
%   amplitudes at the spin frequency: the sensors, the impeller, and the coil current commands.
%   With cancel true, a synchronous current is added that minimizes the sensors' vibration plus
%   p.cancel.currentWeight_mpA times the total synchronous current, which is where the adaptation in
%   amb.flex.runup settles.
sys = amb.flex.plant(spin, r, p);
rigid = amb.model.rotorProperties(p);
period = 1 / p.control.rate_Hz;
n = size(sys.A, 1);
drive = zeros(n, 1);
drive(sys.index.qd) = sys.unbalance * rigid.unbalance_kgm * spin^2;
z = exp(1i * spin * period);
K = controller.Cc * ((z * eye(size(controller.Ac, 1)) - controller.Ac) \ controller.Bc) + controller.Dc;
if controller.delayed
    K = K / z;
end
% The held command reaches the plant half a sample late on average, with the hold's gain of nearly one.
hold_ = (1 - exp(-1i * spin * period)) / (1i * spin * period);
G = (1i * spin * eye(n) - sys.A) \ [sys.B * hold_, drive];
P = sys.C * G(:, 1:4);
fromUnbalance = sys.C * G(:, 5);
loop = (eye(4) - P * K) \ eye(4);
y0 = loop * fromUnbalance;
extra = zeros(4, 1);
u0 = K * y0;
T = loop * P;
U = eye(4) + K * T;
if cancel
    w = p.cancel.currentWeight_mpA;
    extra = -(T' * T + w^2 * (U' * U)) \ (T' * y0 + w^2 * (U' * u0));
end
command = u0 + U * extra;
state = G(:, 1:4) * command + G(:, 5);
out.sensor = y0 + T * extra;
out.command = command;
out.extra = extra;
out.impeller = sys.impeller * state(sys.index.q);
out.bearingForce = rigid.forceCurrentGain * state(sys.index.force) + rigid.channelStiffness .* (sys.bearing * state(sys.index.q));
out.sensitivity = T;
out.currentMap = U;
end
