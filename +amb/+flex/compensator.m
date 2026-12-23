function controller = compensator(design)
%COMPENSATOR An amb.flex.design as one linear system from the sensors to the command, which is
%   strictly proper: command = Cc * x, x = Ac * x + Bc * y.
n = size(design.A, 1);
Kx = design.K(:, 1:n);
Kz = design.K(:, n + 1:end);
controller.Ac = [design.A - design.B * Kx - design.L * design.C, -design.B * Kz;
    zeros(4, n), eye(4)];
controller.Bc = [design.L; design.period * eye(4)];
controller.Cc = -[Kx, Kz];
controller.Dc = zeros(4);
controller.delayed = false;
end
