%% JOINT GRID-SEARCH: two-slope ramps for EPI Gx (optimize ramp-up & ramp-down together)
% ----------------- User params -----------------
gmax = 0.135;               % T/m
dt   = 10e-6;                % s
Nlob = 8;                    % number of readout lobes
Tplat = 1e-3;                % s plateau per lobe
s_up_1   = 169.2;            % T/m/s  (up-ramp slew)
s_down_1 = 244.4;            % T/m/s  (down-ramp slew)
Tr_up_base   = gmax / s_up_1;     % s
Tr_down_base = gmax / s_down_1;   % s
smax_limit = 250;            % T/m/s  upper bound for any ramp segment slew

% --- Convolutional Model Parameters ---
Rheobase = 97.0357;       % T/s 
tc       = 452.64e-6;     % s 

% Grid around mid-point: offsets -grid_span..+grid_span samples
grid_span = 5;
n_up_samp   = max(2, round(Tr_up_base/dt));
n_down_samp = max(2, round(Tr_down_base/dt));
dg_up   = gmax / n_up_samp;                        % grad step per sample on ramp-up
dg_down = gmax / n_down_samp;                      % grad step per sample on ramp-down
t_off   = (-grid_span:grid_span) * dt;
g_off_up   = (-grid_span:grid_span) * dg_up;
g_off_down = (-grid_span:grid_span) * dg_down;

% ----------------- Helper closures -----------------
build_train = @(t1u,g1u,Tr_up,t1d,g1d,Tr_down) ...
    build_epi_train_two_slope(gmax, dt, Tplat, Nlob, t1u,g1u,Tr_up, t1d,g1d,Tr_down);

% --- Evaluate CONV model ---
eval_conv = @(Gx) gwf_to_conv_response(Gx, dt, Rheobase, tc);

% check candidate against Smax after snapping to sample grid
is_valid_two_slope = @(t1u,g1u,Tr_up,t1d,g1d,Tr_down) ...
    local_check_smax(gmax, dt, t1u,g1u,Tr_up, t1d,g1d,Tr_down, smax_limit);

% ----------------- JOINT grid-search (ramp-up & ramp-down together) -----------------
[t_off_grid_U, g_off_grid_U, t_off_grid_D, g_off_grid_D] = ndgrid(t_off, g_off_up, t_off, g_off_down);

N_total = numel(t_off_grid_U);
t_off_vec_U = t_off_grid_U(:);
g_off_vec_U = g_off_grid_U(:);
t_off_vec_D = t_off_grid_D(:);
g_off_vec_D = g_off_grid_D(:);

P_results = inf(N_total, 1);
param_results = zeros(N_total, 4); % Stores [t1u, g1u, t1d, g1d]

if isempty(gcp('nocreate'))
    parpool;
end

parfor k = 1:N_total
    % Get parameters for this iteration
    t_off_k_U = t_off_vec_U(k);
    g_off_k_U = g_off_vec_U(k);
    t_off_k_D = t_off_vec_D(k);
    g_off_k_D = g_off_vec_D(k);
    
    % --- Start: Logic copied from inside old nested loops ---
    % candidate break on up-ramp
    t1u = Tr_up_base/2 + t_off_k_U;
    g1u = gmax/2       + g_off_k_U;
    % bounds (keep at least 1 sample each part; amplitude within [0,gmax])
    t1u = min( max(t1u, dt), Tr_up_base - dt );
    g1u = min( max(g1u, 0),  gmax );

    % candidate break on down-ramp
    t1d = Tr_down_base/2 + t_off_k_D;
    g1d = gmax/2         + g_off_k_D;
    t1d = min( max(t1d, dt), Tr_down_base - dt );
    g1d = min( max(g1d, 0),  gmax );

    % enforce Smax on both segments of up and down ramps
    % 'continue' is valid inside parfor
    if ~is_valid_two_slope(t1u,g1u,Tr_up_base, t1d,g1d,Tr_down_base)
        continue
    end
    
    % build and score
    Gx = build_train(t1u,g1u,Tr_up_base, t1d,g1d,Tr_down_base);
    
    % Call CONV evaluation
    [Rx] = eval_conv(Gx);
    
    % --- MODIFIED: Store results instead of finding minimum ---
    P_results(k)  = max(abs(Rx)); % Get peak
    param_results(k, :) = [t1u, g1u, t1d, g1d];
    % --- End: Logic copied from inside old nested loops ---
end

[bestRx, min_idx] = min(P_results);
if isinf(bestRx)
    error('Grid search failed to find any valid (non-inf) solution.');
end

best_params = param_results(min_idx, :);
best_t1u = best_params(1);
best_g1u = best_params(2);
best_t1d = best_params(3);
best_g1d = best_params(4);

fprintf('Best joint: up(t1=%.3f ms, g1=%.3f mT/m), down(t1=%.3f ms, g1=%.3f mT/m), CONV Rx=%.3f\n', ...
        1e3*best_t1u, 1e3*best_g1u, 1e3*best_t1d, 1e3*best_g1d, bestRx);

% ----------------- Nonlinear refinement with fminsearch (Smax-constrained via penalty) ------------
x0 = [best_t1u, best_g1u, best_t1d, best_g1d];

% --- Objective with CONV model + Smax penalty ---
obj = @(x) conv_obj_gridbuilder_smax(x, gmax, dt, Tplat, Nlob, Tr_up_base, Tr_down_base, Rheobase, tc, smax_limit);

opts = optimset('Display','iter','TolX',1e-6,'TolFun',1e-6,'MaxFunEvals',40000,'MaxIter',2000);
[xopt,fval] = fminsearch(obj, x0, opts);
t1u_opt = xopt(1);  g1u_opt = xopt(2);
t1d_opt = xopt(3);  g1d_opt = xopt(4);

% Build final waveform with SAME builder
Gx_final = build_train(t1u_opt,g1u_opt,Tr_up_base, t1d_opt,g1d_opt,Tr_down_base);

% --- Evaluate final CONV response ---
[Rx_final, tS_ms_final, Sx_final] = gwf_to_conv_response(Gx_final, dt, Rheobase, tc);
Pfinal = max(abs(Rx_final));

fprintf('Refined: up(t1=%.3f ms, g1=%.3f mT/m), down(t1=%.3f ms, g1=%.3f mT/m), CONV Rx=%.3f\n', ...
        1e3*t1u_opt, 1e3*g1u_opt, 1e3*t1d_opt, 1e3*g1d_opt, Pfinal);

% Time & slew
t    = (0:numel(Gx_final)-1)*dt;    
t_ms = t*1e3;
Sx = Sx_final;
tS_ms = tS_ms_final;

% ----------------- Plots -----------------
figure('Color','w');
subplot(3,1,1); 
plot(t_ms, Gx_final, 'b', 'LineWidth', 1.3); hold on; grid on
yline( gmax, '--k','g_{max}'); yline(-gmax,'--k');
xlabel('Time (ms)'); ylabel('G_x (T/m)');
title('EPI G_x with two-slope asymmetric ramps (grid + fminsearch, S_{max}-capped)');

subplot(3,1,2); 
plot(tS_ms, Sx, 'r', 'LineWidth', 1.3); hold on; grid on
yline( smax_limit, '--k','S_{max}'); yline(-smax_limit,'--k');
xlabel('Time (ms)'); ylabel('S_x (T/m/s)');
title('Slew rate of final G_x');

% --- Plot CONV response ---
subplot(3,1,3); 
hold on; grid on
plot(tS_ms_final, Rx_final, 'm', 'LineWidth', 1.7, 'DisplayName', 'Rx (CONV)');
yline(0, '--k', 'HandleVisibility', 'off');
xlabel('Time (ms)'); ylabel('Conv. Response');
title(sprintf('Convolutional Response Rx (max = %.3f)', Pfinal));
legend('Location','best');

% ----------------- Save final waveform -----------------
gwf = [Gx_final(:), zeros(numel(Gx_final),1), zeros(numel(Gx_final),1)];
rf  = zeros(numel(Gx_final),1);
save('epi_gradient_waveform.mat','gwf','rf','dt');
%% ----------------- Local functions -----------------
function Gx = build_epi_train_two_slope(gmax, dt, Tplat, Nlob, t1u,g1u,Tr_up, t1d,g1d,Tr_down)
    % up ramp pieces
    n1u = max(1, round(t1u/dt));       n2u = max(1, round((Tr_up - t1u)/dt));
    t1u = n1u*dt;                       t2u = n2u*dt;        %#ok<NASGU>
    up1 = linspace(0,     g1u,  n1u+1);
    up2 = linspace(g1u,   gmax, n2u+1); up2 = up2(2:end);
    ramp_up = [up1, up2];
    % plateau
    nP = max(0, round(Tplat/dt));
    plat = gmax*ones(1,nP);
    % down ramp pieces
    n1d = max(1, round(t1d/dt));       n2d = max(1, round((Tr_down - t1d)/dt));
    t1d = n1d*dt;                       t2d = n2d*dt;        %#ok<NASGU>
    dn1 = linspace(gmax, g1d,  n1d+1);
    dn2 = linspace(g1d,  0,    n2d+1);  dn2 = dn2(2:end);
    ramp_down = [dn1, dn2];
    lobe = [ramp_up, plat, ramp_down];
    % build alternating train (avoid duplicate endpoints at joins)
    Gx = [];
    for k = 1:Nlob
        lob = (-1)^k * lobe;                  % start negative
        if isempty(Gx), Gx = lob; else, Gx = [Gx, lob(2:end)]; end
    end
end

function ok = local_check_smax(gmax, dt, t1u,g1u,Tr_up, t1d,g1d,Tr_down, smax_limit)
    % snap to sample grid exactly as builder does
    n1u = max(1, round(t1u/dt));        n2u = max(1, round((Tr_up   - t1u)/dt));
    n1d = max(1, round(t1d/dt));        n2d = max(1, round((Tr_down - t1d)/dt));
    tu1 = n1u*dt;                        tu2 = n2u*dt;
    td1 = n1d*dt;                        td2 = n2d*dt;
    % segment slopes (magnitudes)
    su1 = abs(g1u/tu1);
    su2 = abs((gmax - g1u)/tu2);
    sd1 = abs((gmax - g1d)/td1);
    sd2 = abs(g1d/td2);
    ok = all([su1 su2 sd1 sd2] <= smax_limit + 1e-12);
end

% --- Helper function to run the convolutional model ---
function [Rx, tS_ms, Sx] = gwf_to_conv_response(Gx, dt, Rheobase, tc)
    % Calculate Slew rate (Sx) and its time axis (tS)
    Sx = diff(Gx) / dt;
    t = (0:numel(Gx)-1) * dt;
    tS = t(1:end-1) + dt/2; % midpoint times for derivative
    tS_ms = tS * 1e3; % Return this for plotting
    
    N  = numel(Sx);
    Rx = zeros(1,N);
    Rx(1) = 0;
    for i = 2:N
        theta     = tS(1:i);  % Use slew rate time axis
        kernel    = tc ./ (tc + tS(i) - theta).^2;
        kernel(tS(i) - theta <= 0) = 0;
        integrand = Sx(1:i) .* kernel;
        Rx(i)     = (1/Rheobase) * trapz(theta, integrand);
    end
end

% --- Objective function for CONV model with Smax penalty ---
function R = conv_obj_gridbuilder_smax(x, gmax, dt, Tplat, Nlob, Tr_up_base, Tr_down_base, Rheobase, tc, smax_limit)
    % Clamp like the grid-search
    t1u = min( max(x(1), dt),            Tr_up_base  - dt );
    g1u = min( max(x(2), 0),             gmax );
    t1d = min( max(x(3), dt),            Tr_down_base - dt );
    g1d = min( max(x(4), 0),             gmax );
    
    % Smax check; penalize violations
    % Recompute snapped durations for exact slopes
    n1u = max(1, round(t1u/dt));  n2u = max(1, round((Tr_up_base   - t1u)/dt));
    n1d = max(1, round(t1d/dt));  n2d = max(1, round((Tr_down_base - t1d)/dt));
    tu1 = n1u*dt;  tu2 = n2u*dt;  td1 = n1d*dt;  td2 = n2d*dt;
    
    % Handle potential division by zero if tu1/tu2/td1/td2 are zero (e.g., if n1u=0)
    % Though n1u is max(1, ...), we'll add eps for safety
    su1 = abs(g1u/(tu1+eps));
    su2 = abs((gmax - g1u)/(tu2+eps));
    sd1 = abs((gmax - g1d)/(td1+eps));
    sd2 = abs(g1d/(td2+eps));
    
    max_over = max([su1 su2 sd1 sd2] - smax_limit, 0);
    penalty = 0;
    if any(max_over > 0)
        % smooth quadratic penalty; scale to dominate PNS objective when violated
        penalty = 1e6 * (sum((max_over./smax_limit).^2) + 1);
    end
    
    % Same builder as grid-search
    Gx = build_epi_train_two_slope(gmax, dt, Tplat, Nlob, t1u,g1u,Tr_up_base, t1d,g1d,Tr_down_base);
    
    % CONV max response + penalty
    [Rx] = gwf_to_conv_response(Gx, dt, Rheobase, tc);
    max_Rx = max(abs(Rx));
    
    R = max_Rx + penalty;
end
