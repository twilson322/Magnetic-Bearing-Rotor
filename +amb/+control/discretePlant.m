function plant = discretePlant(spin, rotor, parameters)
%DISCRETEPLANT The linear plant at spin (rad/s) sampled at the controller rate with its input held
%   between samples, exactly, from the matrix exponential of the augmented system.
continuous = amb.model.linearPlant(spin, rotor, parameters);
period = 1 / parameters.control.rate_Hz;
n = size(continuous.A, 1);
m = size(continuous.B, 2);
augmented = expm([continuous.A, continuous.B; zeros(m, n + m)] * period);
plant.A = augmented(1:n, 1:n);
plant.B = augmented(1:n, n + 1:end);
plant.C = continuous.C;
plant.period = period;
end
