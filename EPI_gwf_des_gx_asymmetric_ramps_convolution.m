% Parameters
gmax = 0.07;           % T/m
smax_ramp_up = 148.3;       % T/m/s
smax_ramp_down = 207.5;     % T/m/s
dt = 10e-6;             % s
N_trapezoids = 8;       % Number of EPI readout lines (Gx)
plateau_time = 1e-3;    % s (1 ms)
ramp_up_time = gmax/smax_ramp_up;  % s (slew-limited ramp)
ramp_down_time = gmax/smax_ramp_down; % s (slew-limited ramp)

% --- One trapezoid for Gx (readout axis) ---
%t_ramp_up    = 0:dt:ramp_up_time;
%t_ramp_down  = 0:dt:ramp_down_time;
%t_plateau    = 0:dt:plateau_time;

%trapezoid = [linspace(0, gmax, numel(t_ramp_up)), ...
%             gmax*ones(1, numel(t_plateau)), ...
%             linspace(gmax, 0, numel(t_ramp_down))];

% --- Build train of bidirectional trapezoids for Gx ---
numelrup = max(1, round(ramp_up_time/dt));
t_ramp_up = numelrup*dt;
up = linspace(0, gmax, numelrup+1);
numelrdown = max(1, round(ramp_down_time/dt));
t_ramp_down = numelrdown*dt;
down = linspace(gmax, 0, numelrdown+1);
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

%Gx = [];
%for k = 1:N_trapezoids
%    if mod(k,2)==1
%        Gx = [Gx, -trapezoid];
%    else
%        Gx = [Gx, trapezoid];
%    end
%end

% --- Time axis ---
t    = (0:numel(Gx)-1) * dt;    % s
t_ms = t * 1e3;                 % ms

% --- Slew rate (derivative) ---
Sx   = diff(Gx) / dt;           % T/m/s
tS   = t(1:end-1) + dt/2;       % midpoint times for derivative
tS_ms = tS * 1e3;               % ms

idxGx = abs(Gx) > gmax + eps;

% Direction-dependent slew limits
tol = 1e-9;                                 % numeric tolerance
idx_up    =  Sx >  tol;                     % samples on up-ramps
idx_down  =  Sx < -tol;                     % samples on down-ramps

viol_up   =  Sx >  smax_ramp_up  + eps;     % Sx exceeds +limit
viol_down =  Sx < -smax_ramp_down - eps;    % Sx exceeds -limit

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

% Slew (with asymmetric limits)
subplot(3,1,2); hold on; grid on;
plot(tS_ms, Sx, 'b','LineWidth',1.2);
yline( smax_ramp_up,   '--k','+s_{max} (up)');
yline(-smax_ramp_down, '--k','-s_{max} (down)');
if any(viol_up),   plot(tS_ms(viol_up),   Sx(viol_up),   'ro','MarkerSize',6,'DisplayName','up viol.');   end
if any(viol_down), plot(tS_ms(viol_down), Sx(viol_down), 'mo','MarkerSize',6,'DisplayName','down viol.'); end
xlabel('Time (ms)'); ylabel('Slew rate S_x (T/m/s)');
title('Slew rate with direction-dependent limits');
legend('S_x','+limit','-limit','up viol.','down viol.','Location','best');

% Convert Gx to [N x 3] format (Gy,Gz = 0)
gwf_ = [Gx; zeros(size(Gx)); zeros(size(Gx))];
gwf = gwf_.';
rf = zeros(size(Gx)).';
save('epi_gradient_waveform.mat', 'gwf', 'rf', 'dt');

Rheobase = 97.0357;       % T/s
tc       = 226.32e-6;     % s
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

subplot(3,1,3);
plot(tS_ms, Rx, 'm','LineWidth',1.8); grid on; hold on;
[max_Rx, max_idx] = max(Rx); max_time = tS_ms(max_idx);
plot(max_time, max_Rx, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('Time (ms)'); ylabel('R_x(t) (a.u.)'); title(sprintf('Response R_x(t) - Max: %.3f', max_Rx));