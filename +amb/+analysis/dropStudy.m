function study = dropStudy(p)
%DROPSTUDY The rotor losing its magnets at full speed, over a range of backup-bearing friction, and the
%   lift back to the center, with the power returning at different moments of the turn.
r = amb.flex.finiteElements(p);
d = p.drop;
spin = p.speed.max_rpm * pi / 30;
designs = amb.flex.schedule(r, p);
study.parameters = p;
options = struct('spin_radps', spin, 'friction', d.friction, 'offTime_s', d.offTime_s, 'duration_s', d.duration_s);
study.friction = d.frictionSweep;
for k = 1:numel(d.frictionSweep)
    options.friction = d.frictionSweep(k);
    run = amb.flex.drop(designs, r, p, options);
    study.peakContact_N(k) = run.peakContact_N;
    study.meanContact_N(k) = run.meanContact_N;
    study.whirl_Hz(k, :) = run.whirl_radps / (2 * pi);
    study.recovered(k) = run.recovered;
    study.reachedMagnets(k) = run.reachedMagnets;
    study.timeToMagnets_s(k) = size(find(any(run.bearing_m, 2)), 1) * (run.time_s(2) - run.time_s(1));
    study.contactAfterPower_s(k) = max(0, run.lastContact_s - d.offTime_s);
    study.runs{k} = struct('time_s', run.time_s(1:2:end), 'bearing_m', run.bearing_m(1:2:end, :), 'contactForce_N', run.contactForce_N(1:2:end, :));
    fprintf('friction %.2f: peak %.0f N, whirl %.0f Hz, lifted %d\n', d.frictionSweep(k), run.peakContact_N, run.whirl_radps(1) / (2 * pi), run.recovered);
end
options.friction = d.friction;
for k = 1:d.phases
    options.offTime_s = 0.06 + (k - 1) / d.phases * 2 * pi / spin;
    options.duration_s = options.offTime_s + 0.15;
    run = amb.flex.drop(designs, r, p, options);
    study.lifted(k) = run.recovered;
end
fprintf('lifts: %d of %d\n', sum(study.lifted), d.phases);
end
