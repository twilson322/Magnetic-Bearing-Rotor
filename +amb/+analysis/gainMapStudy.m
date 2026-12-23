function result = gainMapStudy(parameters)
%GAINMAPSTUDY Stability and peak sensitivity at standstill over a grid of proportional and
%   derivative gains, with the integral gain and filter held at their defaults. The sampled plant's
%   frequency response is computed once and reused for every gain pair.
rotor = amb.model.rotorProperties(parameters);
plant = amb.control.discretePlant(0, rotor, parameters);
controllerTerms = amb.control.controllerTerms(parameters);
frequencies = logspace(0, log10(0.998 * parameters.control.rate_Hz / 2), 240);
z = exp(2i * pi * frequencies * controllerTerms.period);
P = zeros(4, 4, numel(z));
for frequencyIndex = 1:numel(z)
    P(:, :, frequencyIndex) = plant.C * ((z(frequencyIndex) * eye(16) - plant.A) \ plant.B);
end
proportional = parameters.study.mapProportional_Apm;
derivative = parameters.study.mapDerivative_Aspm;
result.proportional_Apm = proportional;
result.derivative_Aspm = derivative;
result.stable = false(numel(derivative), numel(proportional));
result.peak_dB = nan(numel(derivative), numel(proportional));
for proportionalIndex = 1:numel(proportional)
    for derivativeIndex = 1:numel(derivative)
        trialParameters = parameters;
        trialParameters.control.proportional_Apm = proportional(proportionalIndex);
        trialParameters.control.derivative_Aspm = derivative(derivativeIndex);
        loop = amb.control.closedLoop(0, rotor, trialParameters);
        result.stable(derivativeIndex, proportionalIndex) = max(loop.magnitude) < 1;
        if ~result.stable(derivativeIndex, proportionalIndex)
            continue
        end
        peak = 0;
        for frequencyIndex = 1:numel(z)
            K = (proportional(proportionalIndex) + ...
                controllerTerms.integral * controllerTerms.period * z(frequencyIndex) / ...
                (z(frequencyIndex) - 1) + derivative(derivativeIndex) * ...
                controllerTerms.filterGain * (z(frequencyIndex) - 1) / ...
                (z(frequencyIndex) - controllerTerms.filterPole)) * ...
                z(frequencyIndex)^(-controllerTerms.delaySamples);
            peak = max(peak, max(abs(diag(inv(eye(4) + K * P(:, :, frequencyIndex))))));
        end
        result.peak_dB(derivativeIndex, proportionalIndex) = 20 * log10(peak);
    end
end
end
