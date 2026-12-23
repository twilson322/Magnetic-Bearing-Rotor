function [rate, out] = plantDerivative(state, currentReference, spin, spinRate, angle, rotor, ...
    parameters, options)
%PLANTDERIVATIVE Time derivative of the rotor on its magnetic bearings at spin speed spin (rad/s).
%   state = [r (4); rDot (4); coilCurrent (4); forceCurrent (4)], with channels ordered [Ax, Ay, Bx,
%   By] and r = [x; y; slopeX; slopeY]. coilCurrent follows the amplifier, whose output voltage is
%   limited unless options.voltageLimited is false, and forceCurrent lags it by the eddy-current
%   time constant. Magnet forces use the nonlinear law, and backup bearings at the magnetic bearings
%   push back once the rotor's radial displacement there exceeds their clearance. angle is the
%   rotor's angle for the unbalance force, spinRate the spin acceleration. options.extraForce adds a
%   generalized force (4).
position = state(1:4);
rDot = state(5:8);
coil = state(9:12);
forceCurrent = state(13:16);
atBearings = rotor.toBearings * position;
bearingVelocity = rotor.toBearings * rDot;
force = amb.model.magnetForce(atBearings, forceCurrent, rotor, parameters);
contact = zeros(4, 1);
for b = 1:2
    axes_ = 2 * b - 1:2 * b;
    radial = norm(atBearings(axes_));
    if radial > parameters.backup.clearance_m
        direction = atBearings(axes_) / radial;
        penetrationRate = direction' * bearingVelocity(axes_);
        contact(axes_) = -max(0, parameters.backup.stiffness_Npm * ...
            (radial - parameters.backup.clearance_m) + ...
            parameters.backup.damping_Nspm * penetrationRate) * direction;
    end
end
unbalanceParameters = rotor.unbalance_kgm;
unbalance = unbalanceParameters * spin^2 * [cos(angle);
    sin(angle)] + unbalanceParameters * spinRate * [-sin(angle);
    cos(angle)];
generalized = rotor.toBearings' * (force + contact) + options.extraForce + ...
    rotor.toUnbalance' * unbalance + [0;
    -rotor.mass * parameters.gravity_mps2;
    0;
    0];
acceleration = rotor.massMatrix \ (generalized - spin * rotor.gyroscopic * rDot);
voltage = rotor.amplifierGain * (currentReference - coil);
if options.voltageLimited
    voltage = min(max(voltage, -parameters.amplifier.maxVoltage_V), ...
        parameters.amplifier.maxVoltage_V);
end
coilRate = (voltage - parameters.coil.resistance_ohm * coil - ...
    rotor.forceCurrentGain * bearingVelocity) / parameters.coil.inductance_H;
if parameters.coil.eddyLag_s > 0
    forceRate = (coil - forceCurrent) / parameters.coil.eddyLag_s;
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
