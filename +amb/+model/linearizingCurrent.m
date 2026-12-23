function current = linearizingCurrent(command, displacement, rotor, parameters)
%LINEARIZINGCURRENT Control current (A) that makes a magnet pair at displacement (m) push with the
%   force the linear model expects from command (A), forceCurrentGain * command + channelStiffness *
%   displacement. Near the center it equals command. It solves amb.model.magnetForce for the
%   current, which is a quadratic, and limits the displacement to the backup bearings' clearance
%   plus a little.
airGap = parameters.bearing.airGap_m;
biasCurrent = parameters.bearing.biasCurrent_A;
gapChange = min(max(displacement, -1.3 * parameters.backup.clearance_m), ...
    1.3 * parameters.backup.clearance_m);
wanted = (rotor.forceCurrentGain * command + rotor.channelStiffness .* gapChange) / ...
    rotor.magnetConstant;
near = 1 ./ (airGap - gapChange).^2;
far = 1 ./ (airGap + gapChange).^2;
% near*(biasCurrent + i)^2 - far*(biasCurrent - i)^2 = wanted
a = near - far;
b = 2 * biasCurrent * (near + far);
controllerTerms = biasCurrent^2 * (near - far) - wanted;
% This form of the root stays accurate when a is zero.
current = -2 * controllerTerms ./ (b + sqrt(max(b.^2 - 4 * a .* controllerTerms, 0)));
end
