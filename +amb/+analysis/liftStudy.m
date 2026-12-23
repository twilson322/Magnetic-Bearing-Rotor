function result = liftStudy(parameters)
%LIFTSTUDY Lift the rotor off its backup bearings with the controller switched on from empty
%   integrators, and report when it leaves the backup bearings, whether it touches them again, its
%   overshoot above center and when both journals stay within settleBand_m of center.
rotor = amb.model.rotorProperties(parameters);
scenario = struct('duration_s', parameters.sim.liftDuration_s, 'state', ...
    amb.sim.restingState(rotor, parameters), 'controller', [], ...
    'spin_radps', 0, 'spinRate_radps2', 0, 'noise', false, 'load', [], 'injection', [], ...
        'recordEvery', 2, 'voltageLimited', true);
out = amb.sim.simulate(parameters, scenario);
result.time_s = out.time_s;
result.bearing_m = out.bearing_m;
result.reference_A = out.reference_A;
result.voltage_V = out.voltage_V;
result.contact = out.contact;
lift = find(~out.contact, 1);
result.liftoff_s = out.time_s(lift);
result.touchesAgain = any(out.contact(lift:end));
radial = [hypot(out.bearing_m(:, 1), out.bearing_m(:, 2)), ...
    hypot(out.bearing_m(:, 3), out.bearing_m(:, 4))];
outside = find(max(radial, [], 2) > parameters.study.settleBand_m, 1, 'last');
result.settle_s = out.time_s(min(outside + 1, numel(out.time_s)));
result.overshoot_m = max(0, max(max(out.bearing_m(:, [2, 4]))));
result.peakVoltage_V = out.peakVoltage_V;
result.peakReference_A = max(max(abs(out.reference_A)));
result.voltageSaturatedFor_s = sum(out.voltageSaturated) / parameters.control.rate_Hz;
result.final_m = out.bearing_m(end, :);
end
