function [response, frequencies] = measureResponse(controller, r, p)
%MEASURERESPONSE Frequency response from the bearings' current commands to the sensors in the x plane, as a
%   machine operator would measure it: the levitated rotor stands still, a sine is added to one
%   bearing's command at a time, and commands and noisy sensors are correlated with it.
%   Injecting at A and then B gives P = Y / U, two by two, at every frequency.
c = p.identify;
period = 1 / p.control.rate_Hz;
sys = amb.flex.plant(0, r, p);
n = size(sys.A, 1);
block = expm([sys.A, sys.B; zeros(4, n + 4)] * period);
A = block(1:n, 1:n);
B = block(1:n, n + 1:end);
frequencies = c.frequencies_Hz;
response = zeros(2, 2, numel(frequencies));
settle = round(c.settle_s / period);
randn('state', p.sim.seed); %#ok<RAND>
channels = [1, 3];
for f = 1:numel(frequencies)
    w = 2 * pi * frequencies(f);
    % A whole number of cycles, so the sine's own offset and harmonics cancel.
    count = round(round(c.measure_s * frequencies(f)) / frequencies(f) / period);
    phase = exp(-1i * w * (0:settle + count - 1) * period);
    noise = p.sensor.noise_m * randn(4, settle + count, 2);
    Y = zeros(2);
    U = zeros(2);
    for column = 1:2
        x = zeros(n, 1);
        k = zeros(size(controller.Ac, 1), 1);
        for step = 1:settle + count
            y = sys.C * x + noise(:, step, column);
            command = controller.Cc * k;
            command(channels(column)) = command(channels(column)) - c.amplitude_A * imag(phase(step));
            k = controller.Ac * k + controller.Bc * y;
            x = A * x + B * command;
            if step > settle
                Y(:, column) = Y(:, column) + y(channels) * phase(step);
                U(:, column) = U(:, column) + command(channels) * phase(step);
            end
        end
    end
    response(:, :, f) = Y / U;
end
end
