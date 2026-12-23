function out = runup(designs, rotor, parameters, cancel)
%RUNUP The flexible rotor from standstill to parameters.speed.max_rpm in parameters.cancel.runup_s
%   under the scheduled controller, with unbalance, sensor noise and runout, and with or without
%   unbalance cancellation. The rotor and controller are linear and re-sampled every 100 rpm. The
%   canceller multiplies the sensors by exp(-i * angle), low-pass filters them to get the
%   synchronous vibration, and moves its complex current amplitudes toward the values
%   amb.flex.unbalanceResponse finds best, using the model only for the map from current to
%   vibration.
cancelParameters = parameters.cancel;
period = 1 / parameters.control.rate_Hz;
steps = round(cancelParameters.runup_s / period);
acceleration = parameters.speed.max_rpm * pi / 30 / cancelParameters.runup_s;
rigid = amb.model.rotorProperties(parameters);
sample = @(spin) amb.flex.plant(spin, rotor, parameters);
sys = sample(0);
n = size(sys.A, 1);
x = zeros(n, 1);
control = [];
lastBin = -1;
extra = zeros(4, 1);
filtered = zeros(4, 1);
filteredCommand = zeros(4, 1);
keep = exp(-2 * pi * cancelParameters.filter_Hz * period);
randn('state', parameters.sim.seed); %#ok<RAND>
every = 10;
count = floor(steps / every);
[out.rpm, out.sensorPeak_m, out.impeller_m, out.current_A] = deal(zeros(count, 1));
runoutPhase = [0; -pi / 2; 0.7; 0.7 - pi / 2];
command = zeros(4, 1);
for k = 0:steps - 1
    time = k * period;
    spin = acceleration * time;
    angle_ = acceleration * time^2 / 2;
    bin = floor(spin * 30 / pi / 100);
    if bin ~= lastBin
        lastBin = bin;
        binSpin_radps = (bin * 100 + 50) * pi / 30;
        sys = sample(binSpin_radps);
        index = sys.index;
        block = expm([sys.A, sys.B, ...
            [zeros(2 * rotor.modes, 2 * rotor.modes); eye(2 * rotor.modes); ...
            zeros(8, 2 * rotor.modes)];
            zeros(4 + 2 * rotor.modes, n + 4 + 2 * rotor.modes)] * period);
        Ad = block(1:n, 1:n);
        Bd = block(1:n, n + (1:4));
        forcingInput = block(1:n, n + 5:end);
        controller = amb.flex.scheduled(designs, binSpin_radps);
        if isempty(control)
            control = zeros(size(controller.Ac, 1), 1);
        end
        response = amb.flex.unbalanceResponse(binSpin_radps, controller, rotor, parameters, false);
        sensitivity = response.sensitivity;
        currentMap = response.currentMap;
        currentWeight = cancelParameters.currentWeight_mpA;
        correct = (sensitivity' * sensitivity + currentWeight^2 * (currentMap' * currentMap)) \ ...
            [sensitivity', currentWeight^2 * currentMap'];
    end
    rotation = exp(1i * angle_);
    y = sys.C * x;
    measured = y + parameters.sensor.noise_m * randn(4, 1) + ...
        parameters.sensor.runout_m * cos(angle_ + runoutPhase);
    command = controller.Cc * control;
    if cancel && binSpin_radps * 30 / pi > cancelParameters.minimum_rpm
        filtered = keep * filtered + (1 - keep) * 2 * measured / rotation;
        filteredCommand = keep * filteredCommand + ...
            (1 - keep) * 2 * (command + real(extra * rotation)) / rotation;
        extra = extra - cancelParameters.rate_per_s * period * (correct * [filtered;
            filteredCommand]);
    end
    command = command + real(extra * rotation);
    control = controller.Ac * control + controller.Bc * measured;
    middle = acceleration * (time + period / 2)^2 / 2;
    force = real(sys.unbalance * exp(1i * middle)) * rigid.unbalance_kgm * spin^2;
    x = Ad * x + Bd * command + forcingInput * force;
    row = floor(k / every) + 1;
    if row <= count
        out.rpm(row) = spin * 30 / pi;
        out.sensorPeak_m(row) = max(out.sensorPeak_m(row), max(hypot(y([1, 3]), y([2, 4]))));
        impeller = sys.impeller * x(index.q);
        out.impeller_m(row) = max(out.impeller_m(row), norm(impeller));
        out.current_A(row) = max(out.current_A(row), max(abs(command)));
    end
end
end
