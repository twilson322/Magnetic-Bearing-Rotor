function result = loopSensitivity(spin, rotor, parameters, frequencies_Hz)
%LOOPSENSITIVITY Sensitivity of each control channel at spin (rad/s) with all loops closed, as ISO
%   14839-3 measures it: a sine added to one channel's controller output, divided into that
%   channel's total output. For the sampled loop this is the diagonal of S = (I + K(z) P(z))^-1 at z
%   = exp(i*w*T), with P the exactly discretized plant and K the digital PID with its delay. Returns
%   the peak magnitude, its frequency, each channel's magnitude at every frequency and the channels'
%   peaks.
plant = amb.control.discretePlant(spin, rotor, parameters);
controllerTerms = amb.control.controllerTerms(parameters);
magnitude = zeros(4, numel(frequencies_Hz));
for index = 1:numel(frequencies_Hz)
    z = exp(2i * pi * frequencies_Hz(index) * controllerTerms.period);
    P = plant.C * ((z * eye(16) - plant.A) \ plant.B);
    K = (controllerTerms.proportional + controllerTerms.integral * controllerTerms.period * z / ...
        (z - 1) + controllerTerms.derivative * controllerTerms.filterGain * (z - 1) / ...
        (z - controllerTerms.filterPole)) * z^(-controllerTerms.delaySamples);
    magnitude(:, index) = abs(diag(inv(eye(4) + K * P)));
end
[channelPeaks, where] = max(magnitude, [], 2);
[result.peak, channel] = max(channelPeaks);
result.peakFrequency_Hz = frequencies_Hz(where(channel));
result.magnitude = magnitude;
result.channelPeaks = channelPeaks.';
result.frequencies_Hz = frequencies_Hz;
end
