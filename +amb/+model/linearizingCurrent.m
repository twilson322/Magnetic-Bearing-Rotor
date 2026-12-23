function current = linearizingCurrent(command, displacement, q, p)
%LINEARIZINGCURRENT Control current (A) that makes a magnet pair at displacement (m) push with the force the
%   linear model expects from command (A), forceCurrentGain * command + channelStiffness * displacement.
%   Near the center it equals command. It solves amb.model.magnetForce for the current, which is a
%   quadratic, and limits the displacement to the backup bearings' clearance plus a little.
g0 = p.bearing.airGap_m;
i0 = p.bearing.biasCurrent_A;
x = min(max(displacement, -1.3 * p.backup.clearance_m), 1.3 * p.backup.clearance_m);
wanted = (q.forceCurrentGain * command + q.channelStiffness .* x) / q.magnetConstant;
near = 1 ./ (g0 - x).^2;
far = 1 ./ (g0 + x).^2;
% near*(i0 + i)^2 - far*(i0 - i)^2 = wanted
a = near - far;
b = 2 * i0 * (near + far);
c = i0^2 * (near - far) - wanted;
% This form of the root stays accurate when a is zero.
current = -2 * c ./ (b + sqrt(max(b.^2 - 4 * a .* c, 0)));
end
