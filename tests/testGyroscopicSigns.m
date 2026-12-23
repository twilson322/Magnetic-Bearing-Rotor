function testGyroscopicSigns()
% The real-coordinate rotor on springs against the complex-coordinate quartic at every checked
% speed, and forward whirl stiffening with speed while backward whirl softens.
parameters = amb.defaultParameters();
result = amb.analysis.campbellStudy(parameters);
check = result.springCheck;
assert(check.largestRelativeDifference < 1e-9, 'spring rotor differs from the quartic by %.2e', ...
    check.largestRelativeDifference);
assert(all(diff(check.forwardModel_Hz(:, 2)) > 0), 'forward tilt whirl should rise with speed');
assert(all(diff(check.backwardModel_Hz(:, 2)) < 0), 'backward tilt whirl should fall with speed');
end
