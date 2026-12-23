function testUnbalanceOrbitMatchesLinear()
% At constant full speed the nonlinear simulation's synchronous orbit at the sensors matches the
% linear unbalance response that the run-up study and the page's scopes use.
parameters = amb.defaultParameters();
rotor = amb.model.rotorProperties(parameters);
[state, controller] = amb.sim.levitatedState(rotor, parameters);
spin = rotor.maxSpeed_radps;
scenario = struct('duration_s', 0.12, 'state', state, 'controller', controller, 'spin_radps', ...
    spin, 'spinRate_radps2', 0, ...
    'noise', false, 'load', [], 'injection', [], 'recordEvery', 1);
out = amb.sim.simulate(parameters, scenario);
keep = out.time_s > 0.07;
time = out.time_s(keep);
basis = exp(-1i * spin * time);
measured = 2 * mean((out.sensor_m(keep, :) - mean(out.sensor_m(keep, :))) .* basis);
linear = amb.analysis.unbalanceResponse(parameters.speed.max_rpm, rotor, parameters);
predicted = linear.sensor * rotor.unbalance_kgm;
relative = max(abs(measured - predicted)) / max(abs(predicted));
assert(relative < 0.03, 'synchronous orbit differs from the linear prediction by %.1f%%', ...
    100 * relative);
end
