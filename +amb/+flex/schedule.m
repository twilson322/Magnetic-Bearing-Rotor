function designs = schedule(rotor, parameters)
%SCHEDULE Controller designs at every speed in parameters.lqg.schedule_rpm.
rpm = parameters.lqg.schedule_rpm;
for speedIndex = numel(rpm):-1:1
    designs(speedIndex) = amb.flex.design(rpm(speedIndex) * pi / 30, rotor, parameters);
end
end
