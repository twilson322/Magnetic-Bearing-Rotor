function out = drop(designs, r, p, options)
%DROP The spinning flexible rotor losing its magnets and getting them back, with nonlinear magnets.
%   The magnets give no force from the start until options.offTime_s, so the rotor falls on its backup
%   bearings, which push back with a spring and damper once the clearance is used up and rub with dry
%   friction options.friction against the shaft's surface speed.
%   Then the power returns and the controller takes over, starting its estimate from the measured position
%   and speed and moving its target to the center over p.drop.liftTime_s. Commands are converted to
%   currents that give the linear model's force at the measured position.
%   out.reachedMagnets is true if the shaft moved through the whole air gap, which ends the run.
%   The step is p.drop.step_s, with forces held over each step and the coil currents following their commands
%   through the amplifier's lag and limits.
spin = options.spin_radps;
rigid = amb.model.rotorProperties(p);
sys = amb.flex.plant(spin, r, p);
i = sys.index;
m = r.modes;
h = p.drop.step_s;
period = 1 / p.control.rate_Hz;
perControl = round(period / h);
steps = round(options.duration_s / h);
stiffness = repmat(r.frequency_radps.^2, 2, 1);
damping = diag(repmat(2 * p.flex.modalDamping * r.frequency_radps, 2, 1)) + spin * r.gyroscopic;
% The rotor's own dynamics are stepped exactly, because the spin's coupling feeds energy into an explicit
% scheme.
block = expm([zeros(2 * m), eye(2 * m), zeros(2 * m); -diag(stiffness), -damping, eye(2 * m); zeros(2 * m, 6 * m)] * h);
transition = block(1:4 * m, 1:4 * m);
pushed = block(1:4 * m, 4 * m + 1:end);
weight = [zeros(m, 1); -p.gravity_mps2 * r.weightVector];
unbalance = sys.unbalance * rigid.unbalance_kgm * spin^2;
[~, controller] = amb.flex.scheduled(designs, spin);
states = size(controller.A, 1);
q = zeros(2 * m, 1);
qd = zeros(2 * m, 1);
estimate = zeros(states, 1);
integral = zeros(4, 1);
engaged = false;
% The design keeps fewer modes than the rotor, in the same order.
designModes = 2 * (2 + p.lqg.designModes);
rigidDesign = [1, 2, designModes / 2 + (1:2)];
current = zeros(4, 1);
forceCurrent = zeros(4, 1);
command = zeros(4, 1);
lagAmplifier = exp(-2 * pi * p.amplifier.currentBandwidth_Hz * h);
lagEddy = exp(-h / p.coil.eddyLag_s);
limit = p.amplifier.maxCurrent_A - p.bearing.biasCurrent_A;
every = 10;
count = floor(steps / every);
out.time_s = (0:count - 1)' * every * h;
[out.bearing_m, out.current_A] = deal(zeros(count, 4));
[out.contactForce_N, out.whirlRate_radps] = deal(zeros(count, 2));
peak = zeros(1, 2);
toBearings = rigid.toBearings / rigid.toSensors;
surface = spin * p.shaft.diameter_m / 2;
for k = 0:steps - 1
    t = k * h;
    powered = t >= options.offTime_s;
    position = sys.bearing * q;
    speed = sys.bearing * qd;
    if powered && mod(k, perControl) == 0
        measured = sys.sensor * q;
        near = toBearings * measured;
        if ~engaged
            engaged = true;
            resting = measured;
            rigidModes = [1, 2, m + (1:2)];
            estimate(designModes + rigidDesign) = sys.sensor(:, rigidModes) \ (sys.sensor * qd);
        end
        goal = resting * max(0, 1 - (t - options.offTime_s) / p.drop.liftTime_s);
        off = measured - goal;
        % Currents that would hold the rotor still at the target against its weight and the magnets' pull.
        holding = rigid.operatingCurrent - rigid.channelStiffness .* (toBearings * goal) / rigid.forceCurrentGain;
        wanted = holding - controller.K * [estimate; integral];
        command = min(max(amb.model.linearizingCurrent(wanted, near, rigid, p), -limit), limit);
        applied = (amb.model.magnetForce(near, command, rigid, p) - rigid.channelStiffness .* near) / rigid.forceCurrentGain;
        estimate = controller.A * estimate + controller.B * (applied - holding) + controller.L * (off - controller.C * estimate);
        integral = integral + controller.period * off .* (abs(command) < limit);
    end
    current = lagAmplifier * current + (1 - lagAmplifier) * command * powered;
    forceCurrent = lagEddy * forceCurrent + (1 - lagEddy) * current;
    force = zeros(4, 1);
    if powered
        force = amb.model.magnetForce(position, forceCurrent, rigid, p);
    end
    for b = 1:2
        on = 2 * b - 1 + (0:1);
        radial = norm(position(on));
        normal = 0;
        if radial > p.backup.clearance_m
            direction = position(on) / radial;
            normal = max(0, p.drop.backupStiffness_Npm * (radial - p.backup.clearance_m) + p.drop.backupDamping_Nspm * (direction' * speed(on)));
            tangent = [-direction(2); direction(1)];
            sliding = surface + tangent' * speed(on);
            force(on) = force(on) - normal * direction - options.friction * normal * tanh(sliding / 0.05) * tangent;
        end
        peak(b) = max(peak(b), normal);
        if mod(k, every) == 0 && k / every < count
            row = k / every + 1;
            out.contactForce_N(row, b) = normal;
            out.whirlRate_radps(row, b) = (position(on(1)) * speed(on(2)) - position(on(2)) * speed(on(1))) / max(radial, 1e-6)^2;
        end
    end
    if mod(k, every) == 0 && k / every < count
        row = k / every + 1;
        out.bearing_m(row, :) = position';
        out.current_A(row, :) = current';
    end
    motion = transition * [q; qd] + pushed * (sys.bearing' * force + weight + real(unbalance * exp(1i * spin * (t + h / 2))));
    q = motion(1:2 * m);
    qd = motion(2 * m + 1:end);
    position = sys.bearing * q;
    out.reachedMagnets = max(norm(position(1:2)), norm(position(3:4))) >= p.bearing.airGap_m;
    if out.reachedMagnets
        break
    end
end
out.peakContact_N = max(peak);
radii = [hypot(out.bearing_m(:, 1), out.bearing_m(:, 2)), hypot(out.bearing_m(:, 3), out.bearing_m(:, 4))];
tail = out.time_s > options.duration_s - 0.02;
% Held clear of the backup bearings, in the inner half of their clearance.
out.recovered = ~out.reachedMagnets && all(all(radii(tail, :) < 0.5 * p.backup.clearance_m));
out.finalRadius_m = max(max(radii(tail, :)));
before = out.time_s > 0.5 * options.offTime_s & out.time_s < options.offTime_s;
% Backward whirl: the shaft rolls around the clearance against its spin, instead of resting at the bottom.
out.whirl_radps = mean(out.whirlRate_radps(before, :), 1);
out.meanContact_N = mean(sum(out.contactForce_N(before, :), 2));
last = find(any(out.contactForce_N > 0, 2), 1, 'last');
out.lastContact_s = 0;
if ~isempty(last)
    out.lastContact_s = out.time_s(last);
end
end
