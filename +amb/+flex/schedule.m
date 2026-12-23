function s = schedule(r, p)
%SCHEDULE Controller designs at every speed in p.lqg.schedule_rpm.
rpm = p.lqg.schedule_rpm;
for k = numel(rpm):-1:1
    s(k) = amb.flex.design(rpm(k) * pi / 30, r, p);
end
end
