function force = magnetForce(displacement, current, rotor, parameters)
%MAGNETFORCE Force (N) of a differential magnet pair along its axis for rotor displacement (m)
%   toward the positive magnet and control current (A). Each coil carries the bias plus or minus the
%   control current, clipped at zero (a coil current cannot reverse) and at the amplifier's current
%   limit.
airGap = parameters.bearing.airGap_m;
biasCurrent = parameters.bearing.biasCurrent_A;
imax = parameters.amplifier.maxCurrent_A;
toward = min(max(biasCurrent + current, 0), imax);
away = min(max(biasCurrent - current, 0), imax);
force = rotor.magnetConstant * ...
    (toward.^2 ./ (airGap - displacement).^2 - away.^2 ./ (airGap + displacement).^2);
end
