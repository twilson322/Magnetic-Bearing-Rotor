function result = gainMapStudy(p)
%GAINMAPSTUDY Stability and peak sensitivity at standstill over a grid of proportional and derivative
%   gains, with the integral gain and filter held at their defaults. The sampled plant's frequency
%   response is computed once and reused for every gain pair.
q = amb.model.rotorProperties(p);
plant = amb.control.discretePlant(0, q, p);
c = amb.control.controllerTerms(p);
frequencies = logspace(0, log10(0.998 * p.control.rate_Hz / 2), 240);
z = exp(2i * pi * frequencies * c.period);
P = zeros(4, 4, numel(z));
for k = 1:numel(z)
    P(:, :, k) = plant.C * ((z(k) * eye(16) - plant.A) \ plant.B);
end
kp = p.study.mapProportional_Apm;
kd = p.study.mapDerivative_Aspm;
result.proportional_Apm = kp;
result.derivative_Aspm = kd;
result.stable = false(numel(kd), numel(kp));
result.peak_dB = nan(numel(kd), numel(kp));
for i = 1:numel(kp)
    for j = 1:numel(kd)
        trialParameters = p;
        trialParameters.control.proportional_Apm = kp(i);
        trialParameters.control.derivative_Aspm = kd(j);
        loop = amb.control.closedLoop(0, q, trialParameters);
        result.stable(j, i) = max(loop.magnitude) < 1;
        if ~result.stable(j, i)
            continue
        end
        peak = 0;
        for k = 1:numel(z)
            K = (kp(i) + c.integral * c.period * z(k) / (z(k) - 1) + kd(j) * c.filterGain * (z(k) - 1) / (z(k) - c.filterPole)) * z(k)^(-c.delaySamples);
            peak = max(peak, max(abs(diag(inv(eye(4) + K * P(:, :, k))))));
        end
        result.peak_dB(j, i) = 20 * log10(peak);
    end
end
end
