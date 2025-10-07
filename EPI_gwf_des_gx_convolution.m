% Parameters
gmax = 0.01;           % T/m
smax = 150;             % T/m/s
dt = 10e-6;             % s
N_trapezoids = 8;       % Number of EPI readout lines (Gx)
plateau_time = 1e-3;    % s (1 ms)
ramp_time = gmax/smax;  % s (slew-limited ramp)

% --- One trapezoid for Gx (readout axis) ---
t_ramp    = 0:dt:ramp_time;
t_plateau = 0:dt:plateau_time;

trapezoid = [linspace(0, gmax, numel(t_ramp)), ...
             gmax*ones(1, numel(t_plateau)), ...
             linspace(gmax, 0, numel(t_ramp))];

% --- Build train of bidirectional trapezoids for Gx ---
Gx = [];
for k = 1:N_trapezoids
    if mod(k,2)==1
        Gx = [Gx, -trapezoid];
    else
        Gx = [Gx, trapezoid];
    end
end

% --- Time axis ---
t    = (0:numel(Gx)-1) * dt;    % s
t_ms = t * 1e3;                 % ms

% --- Slew rate (derivative) ---
Sx   = diff(Gx) / dt;           % T/m/s
tS   = t(1:end-1) + dt/2;       % midpoint times for derivative
tS_ms = tS * 1e3;               % ms

% --- Limit checks (optional red dots for violations) ---
idxGx = abs(Gx) > gmax + eps;
idxSx = abs(Sx) > smax + eps;

% --- Plots ---
figure('Color','w');

% Gradient
subplot(3,1,1);
plot(t_ms, Gx, 'b', 'LineWidth', 1.2); hold on;
yline( gmax, '--k', 'g_{max}');
yline(-gmax, '--k');
if any(idxGx), plot(t_ms(idxGx), Gx(idxGx), 'r.', 'MarkerSize', 8); end
xlabel('Time (ms)'); ylabel('Gradient G_x (T/m)');
title('EPI Readout Gradient G_x');
legend('G_x','\pm g_{max}','Location','best'); grid on;

% Slew rate
subplot(3,1,2);
plot(tS_ms, Sx, 'b', 'LineWidth', 1.2); hold on;
yline( smax, '--k', 's_{max}');
yline(-smax, '--k');
if any(idxSx), plot(tS_ms(idxSx), Sx(idxSx), 'r.', 'MarkerSize', 8); end
xlabel('Time (ms)'); ylabel('Slew rate S_x (T/m/s)');
title('Slew Rate of G_x');
legend('S_x','\pm s_{max}','Location','best'); grid on;

% Convert Gx to [N x 3] format (Gy,Gz = 0)
gwf_ = [Gx; zeros(size(Gx)); zeros(size(Gx))];
gwf = gwf_.';  % [N x 3] format
% RF vector (all zeros if unused)
rf = zeros(size(Gx)).';
% Save to .mat file
save('epi_gradient_waveform.mat', 'gwf', 'rf', 'dt');

Rheobase = 96.1;          % T/s
tc       = 239.32e-6;     % s
t  = tS;                  % s, same length as Sx
N  = numel(Sx);           % Number of elements in the slew rate vector Sx

Rx = zeros(1,N);          % Creates a row vector of zeros with 1 row and N columns
Rx(1) = 0;
for i = 2:N
    theta     = t(1:i);                                 % 0..t(i)
    kernel    = tc ./ (tc + t(i) - theta).^2;           % the kernel
    kernel(t(i) - theta <= 0) = 0;                      % causality
    integrand = Sx(1:i) .* kernel;                      % Sx(theta)*K(t(i),theta)
    Rx(i)     = (1/Rheobase) * trapz(theta, integrand); % numerical integral using trapezoidal method
end
Rx(1) = 0;

subplot(3,1,3);
plot(tS_ms, Rx, 'm','LineWidth',1.8); grid on; hold on;
[max_Rx, max_idx] = max(Rx); max_time = tS_ms(max_idx);
plot(max_time, max_Rx, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('Time (ms)'); ylabel('R_x(t) (a.u.)'); title(sprintf('Response R_x(t) - Max: %.3f', max_Rx));