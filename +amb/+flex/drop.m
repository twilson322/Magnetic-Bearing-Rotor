function out = drop(designs, rotor, parameters, options)
%DROP The spinning flexible rotor losing its magnets and getting them back, with nonlinear magnets.
%   The magnets give no force from the start until options.offTime_s, so the rotor falls axes its
%   backup bearings, which push back with a spring and damper once the clearance is used up and rub
%   with dry friction options.friction against the shaft's surface speed. Then the power returns and
%   the controller takes over, starting its estimate from the measured position and speed and moving
%   its target to the center over parameters.drop.liftTime_s. Commands are converted to currents
%   that give the linear model's force at the measured position. out.reachedMagnets is true if the
%   shaft moved through the whole air gap, which ends the run. The step is parameters.drop.step_s,
%   with forces held over each step and the coil currents following their commands through the
%   amplifier's lag and limits.
spin = options.spin_radps;
rigid = amb.model.rotorProperties(parameters);
sys = amb.flex.plant(spin, rotor, parameters);
index = sys.index;
modes = rotor.modes;
step = parameters.drop.step_s;
period = 1 / parameters.control.rate_Hz;
perControl = round(period / step);
steps = round(options.duration_s / step);
stiffness = repmat(rotor.frequency_radps.^2, 2, 1);
damping = diag(repmat(2 * parameters.flex.modalDamping * rotor.frequency_radps, 2, 1)) + ...
    spin * rotor.gyroscopic;
% The rotor's own dynamics are stepped exactly, because the spin's coupling feeds energy into an
% explicit scheme.
block = expm([zeros(2 * modes), eye(2 * modes), zeros(2 * modes);
    -diag(stiffness), -damping, eye(2 * modes);
    zeros(2 * modes, 6 * modes)] * step);
transition = block(1:4 * modes, 1:4 * modes);
pushed = block(1:4 * modes, 4 * modes + 1:end);
weight = [zeros(modes, 1); -parameters.gravity_mps2 * rotor.weightVector];
unbalance = sys.unbalance * rigid.unbalance_kgm * spin^2;
[~, controller] = amb.flex.scheduled(designs, spin);
states = size(controller.A, 1);
positions = zeros(2 * modes, 1);
velocities = zeros(2 * modes, 1);
estimate = zeros(states, 1);
integral = zeros(4, 1);
engaged = false;
% The design keeps fewer modes than the rotor, in the same order.
designModes = 2 * (2 + parameters.lqg.designModes);
rigidDesign = [1, 2, designModes / 2 + (1:2)];
current = zeros(4, 1);
forceCurrent = zeros(4, 1);
command = zeros(4, 1);
lagAmplifier = exp(-2 * pi * parameters.amplifier.currentBandwidth_Hz * step);
lagEddy = exp(-step / parameters.coil.eddyLag_s);
limit = parameters.amplifier.maxCurrent_A - parameters.bearing.biasCurrent_A;
every = 10;
count = floor(steps / every);
out.time_s = (0:count - 1)' * every * step;
[out.bearing_m, out.current_A] = deal(zeros(count, 4));
[out.contactForce_N, out.whirlRate_radps] = deal(zeros(count, 2));
peak = zeros(1, 2);
toBearings = rigid.toBearings / rigid.toSensors;
surface = spin * parameters.shaft.diameter_m / 2;
for k = 0:steps - 1
    time = k * step;
    powered = time >= options.offTime_s;
    position = sys.bearing * positions;
    speed = sys.bearing * velocities;
    if powered && mod(k, perControl) == 0
        measured = sys.sensor * positions;
        near = toBearings * measured;
        if ~engaged
            engaged = true;
            resting = measured;
            rigidModes = [1, 2, modes + (1:2)];
            estimate(designModes + rigidDesign) = sys.sensor(:, rigidModes) \ ...
                (sys.sensor * velocities);
        end
        goal = resting * max(0, 1 - (time - options.offTime_s) / parameters.drop.liftTime_s);
        off = measured - goal;
        % Currents that would hold the rotor still at the target against its weight and the magnets'
        % pull.
        holding = rigid.operatingCurrent - rigid.channelStiffness .* (toBearings * goal) / ...
            rigid.forceCurrentGain;
        wanted = holding - controller.K * [estimate; integral];
        command = min(max(amb.model.linearizingCurrent(wanted, near, rigid, parameters), ...
            -limit), limit);
        applied = (amb.model.magnetForce(near, command, rigid, parameters) - ...
            rigid.channelStiffness .* near) / rigid.forceCurrentGain;
        estimate = controller.A * estimate + controller.B * (applied - holding) + ...
            controller.L * (off - controller.C * estimate);
        integral = integral + controller.period * off .* (abs(command) < limit);
    end
    current = lagAmplifier * current + (1 - lagAmplifier) * command * powered;
    forceCurrent = lagEddy * forceCurrent + (1 - lagEddy) * current;
    force = zeros(4, 1);
    if powered
        force = amb.model.magnetForce(position, forceCurrent, rigid, parameters);
    end
    for bearing = 1:2
        axes = 2 * bearing - 1 + (0:1);
        radial = norm(position(axes));
        normal = 0;
        if radial > parameters.backup.clearance_m
            direction = position(axes) / radial;
            normal = max(0, parameters.drop.backupStiffness_Npm * ...
                (radial - parameters.backup.clearance_m) + ...
                parameters.drop.backupDamping_Nspm * (direction' * speed(axes)));
            tangent = [-direction(2); direction(1)];
            sliding = surface + tangent' * speed(axes);
            force(axes) = force(axes) - normal * direction - ...
                options.friction * normal * tanh(sliding / 0.05) * tangent;
        end
        peak(bearing) = max(peak(bearing), normal);
        if mod(k, every) == 0 && k / every < count
            row = k / every + 1;
            out.contactForce_N(row, bearing) = normal;
            out.whirlRate_radps(row, bearing) = (position(axes(1)) * speed(axes(2)) - ...
                position(axes(2)) * speed(axes(1))) / max(radial, 1e-6)^2;
        end
    end
    if mod(k, every) == 0 && k / every < count
        row = k / every + 1;
        out.bearing_m(row, :) = position';
        out.current_A(row, :) = current';
    end
    motion = transition * [positions;
        velocities] + pushed * ...
            (sys.bearing' * force + weight + real(unbalance * exp(1i * spin * (time + step / 2))));
    positions = motion(1:2 * modes);
    velocities = motion(2 * modes + 1:end);
    position = sys.bearing * positions;
    out.reachedMagnets = max(norm(position(1:2)), norm(position(3:4))) >= ...
        parameters.bearing.airGap_m;
    if out.reachedMagnets
        break
    end
end
out.peakContact_N = max(peak);
radii = [hypot(out.bearing_m(:, 1), out.bearing_m(:, 2)), ...
    hypot(out.bearing_m(:, 3), out.bearing_m(:, 4))];
tail = out.time_s > options.duration_s - 0.02;
% Held clear of the backup bearings, in the inner half of their clearance.
out.recovered = ~out.reachedMagnets && ...
    all(all(radii(tail, :) < 0.5 * parameters.backup.clearance_m));
out.finalRadius_m = max(max(radii(tail, :)));
before = out.time_s > 0.5 * options.offTime_s & out.time_s < options.offTime_s;
% Backward whirl: the shaft rolls around the clearance against its spin, instead of resting at the
% bottom.
out.whirl_radps = mean(out.whirlRate_radps(before, :), 1);
out.meanContact_N = mean(sum(out.contactForce_N(before, :), 2));
last = find(any(out.contactForce_N > 0, 2), 1, 'last');
out.lastContact_s = 0;
if ~isempty(last)
    out.lastContact_s = out.time_s(last);
end
end
