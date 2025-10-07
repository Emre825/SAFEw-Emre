% Parameters
gmax = 0.07;            % T/m
smax = 46.7;             % T/m/s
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

% --- Gy: prewinder triangle only (no blips), starts at t=0 ---
% Down from 0 to -gmax, then up to 0. Each leg is slew-limited (ramp_time).
gy_down = linspace(0, -gmax, numel(t_ramp));
gy_up   = linspace(-gmax, 0,  numel(t_ramp));
Gy_pre  = [gy_down, gy_up];                         % duration = 2*ramp_time

% Pad Gy with zeros to match Gx length (Gy is silent during readout)
if numel(Gy_pre) > numel(Gx)
    error('Prewinder longer than readout train; increase N_trapezoids or reduce prewinder.');
end
Gy = [Gy_pre, zeros(1, numel(Gx) - numel(Gy_pre))];

% --- Time axes ---
t    = (0:numel(Gx)-1) * dt;    % s
t_ms = t * 1e3;                 % ms

% --- Slew rates (derivatives) ---
Sx   = diff(Gx) / dt;           % T/m/s
Sy   = diff(Gy) / dt;           % T/m/s
tS   = t(1:end-1) + dt/2;       % midpoint times for derivative
tS_ms = tS * 1e3;               % ms

% --- Limit checks (optional red dots for violations) ---
idxGx = abs(Gx) > gmax + eps;
idxGy = abs(Gy) > gmax + eps;
idxSx = abs(Sx) > smax + eps;
idxSy = abs(Sy) > smax + eps;

% --- Plots ---
figure('Color','w');

% Gradients
subplot(2,1,1);
plot(t_ms, Gx, 'b', 'LineWidth', 1.2); hold on;
plot(t_ms, Gy, 'g', 'LineWidth', 1.2);
yline( gmax, '--k', 'g_{max}');
yline(-gmax, '--k');
if any(idxGx), plot(t_ms(idxGx), Gx(idxGx), 'r.', 'MarkerSize', 8); end
if any(idxGy), plot(t_ms(idxGy), Gy(idxGy), 'r.', 'MarkerSize', 8); end
xlabel('Time (ms)'); ylabel('Gradient (T/m)');
title('EPI Readout G_x (blue) with Prewinder G_y (green)');
legend('G_x','G_y','\pm g_{max}','Location','best'); grid on;

% Slew rates
subplot(2,1,2);
plot(tS_ms, Sx, 'b', 'LineWidth', 1.2); hold on;
plot(tS_ms, Sy, 'g', 'LineWidth', 1.2);
yline( smax, '--k', 's_{max}');
yline(-smax, '--k');
if any(idxSx), plot(tS_ms(idxSx), Sx(idxSx), 'r.', 'MarkerSize', 8); end
if any(idxSy), plot(tS_ms(idxSy), Sy(idxSy), 'r.', 'MarkerSize', 8); end
xlabel('Time (ms)'); ylabel('Slew rate (T/m/s)');
title('Slew Rates S_x (blue) and S_y (green)');
legend('S_x','S_y','\pm s_{max}','Location','best'); grid on;

% Convert Gx and Gy to [N x 3] format
gwf_ = [Gx; Gy; zeros(size(Gx))];  % Three rows, each one represents Gx, Gy and Gz
gwf = gwf_.'; % Three columns, each one represents Gx, Gy and Gz
% RF vector (can be all zeros if unused)
rf_ = zeros(size(Gx));
rf = rf_.';
% Save to .mat file
save('epi_gradient_waveform.mat', 'gwf', 'rf', 'dt');
