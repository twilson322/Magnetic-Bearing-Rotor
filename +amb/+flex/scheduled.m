function [controller, blended] = scheduled(designs, spin)
%SCHEDULED The compensator at spin (rad/s), with every matrix interpolated between the nearest
%   designs. blended is the interpolated design itself, for simulations that need its estimate.
spins = [designs.spin];
spin = min(max(spin, spins(1)), spins(end));
upper = max(2, find(spins >= spin - 1e-9, 1));
share = (spin - spins(upper - 1)) / (spins(upper) - spins(upper - 1));
controller = designs(upper);
for name = {'A', 'B', 'C', 'K', 'L'}
    controller.(name{1}) = (1 - share) * designs(upper - 1).(name{1}) + ...
        share * designs(upper).(name{1});
end
blended = controller;
controller = amb.flex.compensator(controller);
end
