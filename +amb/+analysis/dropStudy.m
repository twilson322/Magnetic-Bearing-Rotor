function study = dropStudy(parameters)
%DROPSTUDY The rotor losing its magnets at full speed, over a range of backup-bearing friction, and
%   the lift back to the center, with the power returning at different moments of the turn.
result = amb.flex.finiteElements(parameters);
drop = parameters.drop;
spin = parameters.speed.max_rpm * pi / 30;
designs = amb.flex.schedule(result, parameters);
study.parameters = parameters;
options = struct('spin_radps', spin, 'friction', drop.friction, 'offTime_s', drop.offTime_s, ...
    'duration_s', drop.duration_s);
study.friction = drop.frictionSweep;
for phaseIndex = 1:numel(drop.frictionSweep)
    options.friction = drop.frictionSweep(phaseIndex);
    run = amb.flex.drop(designs, result, parameters, options);
    study.peakContact_N(phaseIndex) = run.peakContact_N;
    study.meanContact_N(phaseIndex) = run.meanContact_N;
    study.whirl_Hz(phaseIndex, :) = run.whirl_radps / (2 * pi);
    study.recovered(phaseIndex) = run.recovered;
    study.reachedMagnets(phaseIndex) = run.reachedMagnets;
    study.timeToMagnets_s(phaseIndex) = size(find(any(run.bearing_m, 2)), 1) * ...
        (run.time_s(2) - run.time_s(1));
    study.contactAfterPower_s(phaseIndex) = max(0, run.lastContact_s - drop.offTime_s);
    study.runs{phaseIndex} = struct('time_s', run.time_s(1:2:end), 'bearing_m', ...
        run.bearing_m(1:2:end, :), 'contactForce_N', run.contactForce_N(1:2:end, :));
    fprintf('friction %.2f: peak %.0f N, whirl %.0f Hz, lifted %d\n', ...
        drop.frictionSweep(phaseIndex), run.peakContact_N, run.whirl_radps(1) / (2 * pi), ...
        run.recovered);
end
options.friction = drop.friction;
for phaseIndex = 1:drop.phases
    options.offTime_s = 0.06 + (phaseIndex - 1) / drop.phases * 2 * pi / spin;
    options.duration_s = options.offTime_s + 0.15;
    run = amb.flex.drop(designs, result, parameters, options);
    study.lifted(phaseIndex) = run.recovered;
end
fprintf('lifts: %d of %d\n', sum(study.lifted), drop.phases);
end
