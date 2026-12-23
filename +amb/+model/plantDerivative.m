function [rate, out] = plantDerivative(state, currentReference, spin, spinRate, angle, q, p, options)
%PLANTDERIVATIVE Time derivative of the rotor on its magnetic bearings at spin speed spin (rad/s).
%   state = [r (4); rDot (4); coilCurrent (4); forceCurrent (4)], with channels ordered [Ax, Ay, Bx, By]
%   and r = [x; y; slopeX; slopeY]. coilCurrent follows the amplifier, whose output voltage is limited
%   unless options.voltageLimited is false, and forceCurrent lags it by the eddy-current time constant.
%   Magnet forces use the nonlinear law, and backup bearings at the magnetic bearings push back once the
%   rotor's radial displacement there exceeds their clearance. angle is the rotor's angle for the
%   unbalance force, spinRate the spin acceleration. options.extraForce adds a generalized force (4).
r = state(1:4);
rDot = state(5:8);
coil = state(9:12);
forceCurrent = state(13:16);
atBearings = q.toBearings * r;
bearingVelocity = q.toBearings * rDot;
force = amb.model.magnetForce(atBearings, forceCurrent, q, p);
contact = zeros(4, 1);
for b = 1:2
    axes_ = 2 * b - 1:2 * b;
    radial = norm(atBearings(axes_));
    if radial > p.backup.clearance_m
        direction = atBearings(axes_) / radial;
        penetrationRate = direction' * bearingVelocity(axes_);
        contact(axes_) = -max(0, p.backup.stiffness_Npm * (radial - p.backup.clearance_m) + p.backup.damping_Nspm * penetrationRate) * direction;
    end
end
U = q.unbalance_kgm;
unbalance = U * spin^2 * [cos(angle); sin(angle)] + U * spinRate * [-sin(angle); cos(angle)];
generalized = q.toBearings' * (force + contact) + options.extraForce + q.toUnbalance' * unbalance + [0; -q.mass * p.gravity_mps2; 0; 0];
acceleration = q.massMatrix \ (generalized - spin * q.gyroscopic * rDot);
voltage = q.amplifierGain * (currentReference - coil);
if options.voltageLimited
    voltage = min(max(voltage, -p.amplifier.maxVoltage_V), p.amplifier.maxVoltage_V);
end
coilRate = (voltage - p.coil.resistance_ohm * coil - q.forceCurrentGain * bearingVelocity) / p.coil.inductance_H;
if p.coil.eddyLag_s > 0
    forceRate = (coil - forceCurrent) / p.coil.eddyLag_s;
else
    forceRate = coilRate;
end
rate = [rDot; acceleration; coilRate; forceRate];
if nargout > 1
    out.voltage = voltage;
    out.contact = any(contact ~= 0);
    out.bearingDisplacement = atBearings;
end
end
