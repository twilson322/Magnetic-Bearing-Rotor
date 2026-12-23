function out = runup(designs, r, p, cancel)
%RUNUP The flexible rotor from standstill to p.speed.max_rpm in p.cancel.runup_s under the scheduled
%   controller, with unbalance, sensor noise and runout, and with or without unbalance cancellation.
%   The rotor and controller are linear and re-sampled every 100 rpm. The canceller multiplies the sensors
%   by exp(-i * angle), low-pass filters them to get the synchronous vibration, and moves its complex
%   current amplitudes toward the values amb.flex.unbalanceResponse finds best, using the model only for the map
%   from current to vibration.
c = p.cancel;
period = 1 / p.control.rate_Hz;
steps = round(c.runup_s / period);
acceleration = p.speed.max_rpm * pi / 30 / c.runup_s;
rigid = amb.model.rotorProperties(p);
sample = @(spin) amb.flex.plant(spin, r, p);
sys = sample(0);
n = size(sys.A, 1);
x = zeros(n, 1);
control = [];
lastBin = -1;
extra = zeros(4, 1);
filtered = zeros(4, 1);
filteredCommand = zeros(4, 1);
keep = exp(-2 * pi * c.filter_Hz * period);
randn('state', p.sim.seed); %#ok<RAND>
every = 10;
count = floor(steps / every);
[out.rpm, out.sensorPeak_m, out.impeller_m, out.current_A] = deal(zeros(count, 1));
runoutPhase = [0; -pi / 2; 0.7; 0.7 - pi / 2];
command = zeros(4, 1);
for k = 0:steps - 1
    t = k * period;
    spin = acceleration * t;
    angle_ = acceleration * t^2 / 2;
    bin = floor(spin * 30 / pi / 100);
    if bin ~= lastBin
        lastBin = bin;
        at = (bin * 100 + 50) * pi / 30;
        sys = sample(at);
        i = sys.index;
        block = expm([sys.A, sys.B, [zeros(2 * r.modes, 2 * r.modes); eye(2 * r.modes); zeros(8, 2 * r.modes)]; zeros(4 + 2 * r.modes, n + 4 + 2 * r.modes)] * period);
        Ad = block(1:n, 1:n);
        Bd = block(1:n, n + (1:4));
        Fd = block(1:n, n + 5:end);
        k_ = amb.flex.scheduled(designs, at);
        if isempty(control)
            control = zeros(size(k_.Ac, 1), 1);
        end
        response = amb.flex.unbalanceResponse(at, k_, r, p, false);
        T = response.sensitivity;
        U = response.currentMap;
        w = c.currentWeight_mpA;
        correct = (T' * T + w^2 * (U' * U)) \ [T', w^2 * U'];
    end
    rotation = exp(1i * angle_);
    y = sys.C * x;
    measured = y + p.sensor.noise_m * randn(4, 1) + p.sensor.runout_m * cos(angle_ + runoutPhase);
    command = k_.Cc * control;
    if cancel && at * 30 / pi > c.minimum_rpm
        filtered = keep * filtered + (1 - keep) * 2 * measured / rotation;
        filteredCommand = keep * filteredCommand + (1 - keep) * 2 * (command + real(extra * rotation)) / rotation;
        extra = extra - c.rate_per_s * period * (correct * [filtered; filteredCommand]);
    end
    command = command + real(extra * rotation);
    control = k_.Ac * control + k_.Bc * measured;
    middle = acceleration * (t + period / 2)^2 / 2;
    force = real(sys.unbalance * exp(1i * middle)) * rigid.unbalance_kgm * spin^2;
    x = Ad * x + Bd * command + Fd * force;
    row = floor(k / every) + 1;
    if row <= count
        out.rpm(row) = spin * 30 / pi;
        out.sensorPeak_m(row) = max(out.sensorPeak_m(row), max(hypot(y([1, 3]), y([2, 4]))));
        impeller = sys.impeller * x(i.q);
        out.impeller_m(row) = max(out.impeller_m(row), norm(impeller));
        out.current_A(row) = max(out.current_A(row), max(abs(command)));
    end
end
end
