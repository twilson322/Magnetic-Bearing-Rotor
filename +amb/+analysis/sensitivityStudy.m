function result = sensitivityStudy(parameters)
%SENSITIVITYSTUDY Peak sensitivity of every control channel at each spin speed, with the full curves
%   at standstill and full speed, and the closed loop's stability at each speed.
rotor = amb.model.rotorProperties(parameters);
nyquist = parameters.control.rate_Hz / 2;
frequencies = logspace(0, log10(0.998 * nyquist), 400);
rpm = parameters.speed.sensitivity_rpm;
result.rpm = rpm;
result.frequencies_Hz = frequencies;
result.peak = zeros(size(rpm));
result.peakFrequency_Hz = zeros(size(rpm));
result.channelPeaks = zeros(numel(rpm), 4);
result.maxMagnitude = zeros(size(rpm));
for rpmIndex = 1:numel(rpm)
    spin = rpm(rpmIndex) * pi / 30;
    s = amb.control.loopSensitivity(spin, rotor, parameters, frequencies);
    result.peak(rpmIndex) = s.peak;
    result.peakFrequency_Hz(rpmIndex) = s.peakFrequency_Hz;
    result.channelPeaks(rpmIndex, :) = s.channelPeaks;
    loop = amb.control.closedLoop(spin, rotor, parameters);
    result.maxMagnitude(rpmIndex) = max(loop.magnitude);
    if rpmIndex == 1
        result.standstill = s.magnitude;
    end
    if rpmIndex == numel(rpm)
        result.fullSpeed = s.magnitude;
    end
end
result.peak_dB = 20 * log10(result.peak);
[result.worst_dB, worst] = max(result.peak_dB);
result.worstRpm = rpm(worst);
result.worstFrequency_Hz = result.peakFrequency_Hz(worst);
result.zoneLimits = [3, 4, 5];
end
