function study = cancelStudy(parameters)
%CANCELSTUDY Unbalance response of the flexible rotor at every speed with and without the
%   synchronous current, and a run-up through the first bending mode with noise and runout.
result = amb.flex.finiteElements(parameters);
designs = amb.flex.schedule(result, parameters);
study.parameters = parameters;
study.rpm = parameters.cancel.speeds_rpm;
plane = @(orbit) max(abs(orbit([1, 3])));
for rpmIndex = 1:numel(study.rpm)
    spin = study.rpm(rpmIndex) * pi / 30;
    controller = amb.flex.scheduled(designs, spin);
    for caseIndex = 1:2
        response = amb.flex.unbalanceResponse(spin, controller, result, parameters, caseIndex == 2);
        study.sensor_m(rpmIndex, caseIndex) = plane(response.sensor);
        study.impeller_m(rpmIndex, caseIndex) = abs(response.impeller(1));
        study.current_A(rpmIndex, caseIndex) = plane(response.command);
        study.force_N(rpmIndex, caseIndex) = plane(response.bearingForce);
    end
end
study.plain = amb.flex.runup(designs, result, parameters, false);
study.cancelled = amb.flex.runup(designs, result, parameters, true);
end
