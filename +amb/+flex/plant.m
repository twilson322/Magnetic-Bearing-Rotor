function sys = plant(spin, r, p)
%PLANT The flexible rotor on its magnetic bearings at spin (rad/s), linearized as in amb.model.linearPlant.
%   r is amb.flex.finiteElements(p). States [q; qDot; coil currents (4); force currents (4)], inputs the four
%   current references [Ax, Ay, Bx, By], outputs the four sensor displacements. sys.unbalance is the
%   complex generalized force per spin^2 of an eccentric mass moment 1 kg m at the unbalance position,
%   as the real part of sys.unbalance * exp(i * angle).
rigid = amb.model.rotorProperties(p);
if isfield(p, 'magnetScale')
    % Magnets that differ from the model, for identification.
    rigid.forceCurrentGain = rigid.forceCurrentGain * p.magnetScale(1);
    rigid.channelStiffness = rigid.channelStiffness * p.magnetScale(2);
end
m = r.modes;
bearing = [channel(p.bearing.position_m(1)); channel(p.bearing.position_m(2))];
sensor = [channel(p.sensor.position_m(1)); channel(p.sensor.position_m(2))];
n = 4 * m + 8;
q = 1:2 * m;
qd = 2 * m + q;
coil = 4 * m + (1:4);
force = coil + 4;
L = p.coil.inductance_H;
A = zeros(n);
A(q, qd) = eye(2 * m);
A(qd, q) = -diag(repmat(r.frequency_radps.^2, 2, 1)) + bearing' * diag(rigid.channelStiffness) * bearing;
A(qd, qd) = -diag(repmat(2 * p.flex.modalDamping * r.frequency_radps, 2, 1)) - spin * r.gyroscopic;
A(qd, force) = bearing' * rigid.forceCurrentGain;
A(coil, coil) = -(rigid.amplifierGain + p.coil.resistance_ohm) / L * eye(4);
A(coil, qd) = -rigid.forceCurrentGain / L * bearing;
A(force, coil) = eye(4) / p.coil.eddyLag_s;
A(force, force) = -eye(4) / p.coil.eddyLag_s;
B = zeros(n, 4);
B(coil, :) = rigid.amplifierGain / L * eye(4);
sys.A = A;
sys.B = B;
sys.C = [sensor, zeros(4, n - 2 * m)];
sys.bearing = bearing;
sys.sensor = sensor;
sys.index = struct('q', q, 'qd', qd, 'coil', coil, 'force', force);
at = r.shape(p.unbalance.position_m)';
sys.unbalance = [at; -1i * at];
sys.impeller = channel(p.unbalance.position_m);

    function rows = channel(z)
        shape = r.shape(z);
        rows = [shape, zeros(1, m); zeros(1, m), shape];
    end
end
