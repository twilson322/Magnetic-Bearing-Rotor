function result = sensitivityStudy(p)
%SENSITIVITYSTUDY Peak sensitivity of every control channel at each spin speed, with the full curves at
%   standstill and full speed, and the closed loop's stability at each speed.
q = amb.model.rotorProperties(p);
nyquist = p.control.rate_Hz / 2;
frequencies = logspace(0, log10(0.998 * nyquist), 400);
rpm = p.speed.sensitivity_rpm;
result.rpm = rpm;
result.frequencies_Hz = frequencies;
result.peak = zeros(size(rpm));
result.peakFrequency_Hz = zeros(size(rpm));
result.channelPeaks = zeros(numel(rpm), 4);
result.maxMagnitude = zeros(size(rpm));
for k = 1:numel(rpm)
    spin = rpm(k) * pi / 30;
    s = amb.control.loopSensitivity(spin, q, p, frequencies);
    result.peak(k) = s.peak;
    result.peakFrequency_Hz(k) = s.peakFrequency_Hz;
    result.channelPeaks(k, :) = s.channelPeaks;
    loop = amb.control.closedLoop(spin, q, p);
    result.maxMagnitude(k) = max(loop.magnitude);
    if k == 1
        result.standstill = s.magnitude;
    end
    if k == numel(rpm)
        result.fullSpeed = s.magnitude;
    end
end
result.peak_dB = 20 * log10(result.peak);
[result.worst_dB, worst] = max(result.peak_dB);
result.worstRpm = rpm(worst);
result.worstFrequency_Hz = result.peakFrequency_Hz(worst);
result.zoneLimits = [3, 4, 5];
end
