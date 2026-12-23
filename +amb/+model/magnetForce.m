function force = magnetForce(displacement, current, q, p)
%MAGNETFORCE Force (N) of a differential magnet pair along its axis for rotor displacement (m) toward the
%   positive magnet and control current (A). Each coil carries the bias plus or minus the control current,
%   clipped at zero (a coil current cannot reverse) and at the amplifier's current limit.
g0 = p.bearing.airGap_m;
i0 = p.bearing.biasCurrent_A;
imax = p.amplifier.maxCurrent_A;
toward = min(max(i0 + current, 0), imax);
away = min(max(i0 - current, 0), imax);
force = q.magnetConstant * (toward.^2 ./ (g0 - displacement).^2 - away.^2 ./ (g0 + displacement).^2);
end
