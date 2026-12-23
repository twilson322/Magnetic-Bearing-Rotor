function state = restingState(q, p)
%RESTINGSTATE The rotor at rest on its backup bearings with the magnets' control currents at zero: each
%   bearing journal sits below center by the clearance plus the backup's compression under its share of
%   the weight.
weight = [0; q.mass * p.gravity_mps2; 0; 0];
share = q.toBearings([2, 4], [2, 4])' \ weight([2, 4]);
drop = -p.backup.clearance_m - share / p.backup.stiffness_Npm;
state = zeros(16, 1);
state([2, 4]) = q.toBearings([2, 4], [2, 4]) \ drop;
end
