% Parameters
gmax = 0.135;           % T/m
smax = 250;             % T/m/s
dt = 10e-6;             % s
N_trapezoids = 8;       % Number of EPI readout lines (Gx)
plateau_time = 1e-3;    % s (1 ms)
ramp_time = gmax/smax;  % s (slew-limited ramp)

% --- Build train of bidirectional trapezoids for Gx ---
numelr = max(1, round(ramp_time/dt));
t_ramp = numelr*dt;
up = linspace(0, gmax, numelr+1);
down = linspace(gmax, 0, numelr+1);
numelp = max(0, round(plateau_time/dt));
plat = gmax*ones(1,numelp);
lobe = [up, plat, down];
% build alternating train (avoid duplicate endpoints at joins)
Gx = [];
for k = 1:N_trapezoids
    lob = (-1)^k * lobe; 
    if isempty(Gx) 
        Gx = lob; 
    else 
        Gx = [Gx, lob(2:end)]; 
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
subplot(2,1,1);
plot(t_ms, Gx, 'b', 'LineWidth', 1.2); hold on;
yline( gmax, '--k', 'g_{max}');
yline(-gmax, '--k');
if any(idxGx), plot(t_ms(idxGx), Gx(idxGx), 'r.', 'MarkerSize', 8); end
xlabel('Time (ms)'); ylabel('Gradient G_x (T/m)');
title('EPI Readout Gradient G_x');
legend('G_x','\pm g_{max}','Location','best'); grid on;

% Slew rate
subplot(2,1,2);
plot(tS_ms, Sx, 'b', 'LineWidth', 1.2); hold on;
yline( smax, '--k', 's_{max}');
yline(-smax, '--k');
if any(idxSx), plot(tS_ms(idxSx), Sx(idxSx), 'r.', 'MarkerSize', 8); end
xlabel('Time (ms)'); ylabel('Slew rate S_x (T/m/s)');
title('Slew Rate of G_x');
legend('S_x','\pm s_{max}','Location','best'); grid on;

gwf = [Gx(:) zeros(numel(Gx),1) zeros(numel(Gx),1)];
rf  = zeros(numel(Gx),1);
save('epi_gradient_waveform.mat','gwf','rf','dt');



