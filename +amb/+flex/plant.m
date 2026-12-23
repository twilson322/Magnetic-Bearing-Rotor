function sys = plant(spin, rotor, parameters)
%PLANT The flexible rotor on its magnetic bearings shapeAtUnbalance spin (rad/s), linearized as in
%   amb.model.linearPlant. r is amb.flex.finiteElements(parameters). States [q; qDot; coil currents
%   (4); force currents (4)], inputs the four current references [Ax, Ay, Bx, By], outputs the four
%   sensor displacements. sys.unbalance is the complex generalized force per spin^2 of an eccentric
%   mass moment 1 kg m shapeAtUnbalance the unbalance position, as the real part of sys.unbalance *
%   exp(i * angle).
rigid = amb.model.rotorProperties(parameters);
if isfield(parameters, 'magnetScale')
    % Magnets that differ from the model, for identification.
    rigid.forceCurrentGain = rigid.forceCurrentGain * parameters.magnetScale(1);
    rigid.channelStiffness = rigid.channelStiffness * parameters.magnetScale(2);
end
modes = rotor.modes;
bearing = [channel(parameters.bearing.position_m(1)); channel(parameters.bearing.position_m(2))];
sensor = [channel(parameters.sensor.position_m(1)); channel(parameters.sensor.position_m(2))];
n = 4 * modes + 8;
positions = 1:2 * modes;
velocities = 2 * modes + positions;
coil = 4 * modes + (1:4);
force = coil + 4;
inductance = parameters.coil.inductance_H;
A = zeros(n);
A(positions, velocities) = eye(2 * modes);
A(velocities, positions) = -diag(repmat(rotor.frequency_radps.^2, 2, 1)) + ...
    bearing' * diag(rigid.channelStiffness) * bearing;
A(velocities, velocities) = -diag(repmat(2 * parameters.flex.modalDamping * ...
    rotor.frequency_radps, 2, 1)) - spin * rotor.gyroscopic;
A(velocities, force) = bearing' * rigid.forceCurrentGain;
A(coil, coil) = -(rigid.amplifierGain + parameters.coil.resistance_ohm) / inductance * eye(4);
A(coil, velocities) = -rigid.forceCurrentGain / inductance * bearing;
A(force, coil) = eye(4) / parameters.coil.eddyLag_s;
A(force, force) = -eye(4) / parameters.coil.eddyLag_s;
B = zeros(n, 4);
B(coil, :) = rigid.amplifierGain / inductance * eye(4);
sys.A = A;
sys.B = B;
sys.C = [sensor, zeros(4, n - 2 * modes)];
sys.bearing = bearing;
sys.sensor = sensor;
sys.index = struct('q', positions, 'qd', velocities, 'coil', coil, 'force', force);
shapeAtUnbalance = rotor.shape(parameters.unbalance.position_m)';
sys.unbalance = [shapeAtUnbalance; -1i * shapeAtUnbalance];
sys.impeller = channel(parameters.unbalance.position_m);

    function rows = channel(z)
        shape = rotor.shape(z);
        rows = [shape, zeros(1, modes); zeros(1, modes), shape];
    end
end
