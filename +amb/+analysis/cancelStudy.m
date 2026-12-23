function study = cancelStudy(p)
%CANCELSTUDY Unbalance response of the flexible rotor at every speed with and without the synchronous
%   current, and a run-up through the first bending mode with noise and runout.
r = amb.flex.finiteElements(p);
designs = amb.flex.schedule(r, p);
study.parameters = p;
study.rpm = p.cancel.speeds_rpm;
plane = @(z) max(abs(z([1, 3])));
for n = 1:numel(study.rpm)
    spin = study.rpm(n) * pi / 30;
    controller = amb.flex.scheduled(designs, spin);
    for c = 1:2
        response = amb.flex.unbalanceResponse(spin, controller, r, p, c == 2);
        study.sensor_m(n, c) = plane(response.sensor);
        study.impeller_m(n, c) = abs(response.impeller(1));
        study.current_A(n, c) = plane(response.command);
        study.force_N(n, c) = plane(response.bearingForce);
    end
end
study.plain = amb.flex.runup(designs, r, p, false);
study.cancelled = amb.flex.runup(designs, r, p, true);
end
