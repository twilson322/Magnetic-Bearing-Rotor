function [response, frequencies] = measureResponse(controller, rotor, parameters)
%MEASURERESPONSE Frequency response from the bearings' current commands to the sensors in the x
%   plane, as a machine operator would measure it: the levitated rotor stands still, a sine is added
%   to one bearing's command at a time, and commands and noisy sensors are correlated with it.
%   Injecting at A and then B gives P = Y / U, two by two, at every frequency.
identify = parameters.identify;
period = 1 / parameters.control.rate_Hz;
sys = amb.flex.plant(0, rotor, parameters);
n = size(sys.A, 1);
block = expm([sys.A, sys.B; zeros(4, n + 4)] * period);
A = block(1:n, 1:n);
B = block(1:n, n + 1:end);
frequencies = identify.frequencies_Hz;
response = zeros(2, 2, numel(frequencies));
settle = round(identify.settle_s / period);
randn('state', parameters.sim.seed); %#ok<RAND>
channels = [1, 3];
for frequencyIndex = 1:numel(frequencies)
    omega = 2 * pi * frequencies(frequencyIndex);
    % A whole number of cycles, so the sine's own offset and harmonics cancel.
    count = round(round(identify.measure_s * frequencies(frequencyIndex)) / ...
        frequencies(frequencyIndex) / period);
    phase = exp(-1i * omega * (0:settle + count - 1) * period);
    noise = parameters.sensor.noise_m * randn(4, settle + count, 2);
    Y = zeros(2);
    U = zeros(2);
    for column = 1:2
        x = zeros(n, 1);
        controllerState = zeros(size(controller.Ac, 1), 1);
        for step = 1:settle + count
            y = sys.C * x + noise(:, step, column);
            command = controller.Cc * controllerState;
            command(channels(column)) = command(channels(column)) - ...
                identify.amplitude_A * imag(phase(step));
            controllerState = controller.Ac * controllerState + controller.Bc * y;
            x = A * x + B * command;
            if step > settle
                Y(:, column) = Y(:, column) + y(channels) * phase(step);
                U(:, column) = U(:, column) + command(channels) * phase(step);
            end
        end
    end
    response(:, :, frequencyIndex) = Y / U;
end
end
