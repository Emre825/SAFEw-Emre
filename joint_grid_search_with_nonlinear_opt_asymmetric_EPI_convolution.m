%% JOINT GRID-SEARCH: two-slope ramps for EPI Gx (optimize ramp-up & ramp-down together)

% ----------------- User params -----------------
gmax = 0.01;                 % T/m
dt   = 10e-6;                 % s
Nlob = 8;                     % number of readout lobes
Tplat = 1e-3;                 % s plateau per lobe
s_up_1   = 123.8;               % T/m/s  (up-ramp slew)
s_down_1 = 190.1;               % T/m/s  (down-ramp slew)
Tr_up_base   = gmax / s_up_1;     % s
Tr_down_base = gmax / s_down_1;   % s

% Grid around mid-point (e.g., 5x5): offsets -grid_span..+grid_span samples
grid_span = 2;                                    
n_up_samp   = max(2, round(Tr_up_base/dt));
n_down_samp = max(2, round(Tr_down_base/dt));
dg_up   = gmax / n_up_samp;                        % grad step per sample on ramp-up
dg_down = gmax / n_down_samp;                      % grad step per sample on ramp-down
t_off   = (-grid_span:grid_span) * dt;
g_off_up   = (-grid_span:grid_span) * dg_up;
g_off_down = (-grid_span:grid_span) * dg_down;

% SAFE hardware
hw = safe_example_hw_peripheral();

% ----------------- Helper closures -----------------
% Build one lobe with chosen two-slope ramps (up & down breakpoints)
%   up:   (t1u,g1u) on 0->gmax over Tr_up;   down: (t1d,g1d) on gmax->0 over Tr_down
% Uses linear segments per part; concatenates Nlob lobes alternating signs.
build_train = @(t1u,g1u,Tr_up,t1d,g1d,Tr_down) ...
    build_epi_train_two_slope(gmax, dt, Tplat, Nlob, t1u,g1u,Tr_up, t1d,g1d,Tr_down);

% Evaluate SAFE PNS (returns max-norm %)
eval_pns = @(Gx) max( sqrt(sum( safe_gwf_to_pns( [Gx(:) zeros(numel(Gx),2)], ...
                                                 zeros(numel(Gx),1), dt, hw, 1 ).^2, 2)) );

% ----------------- JOINT grid-search (ramp-up & ramp-down together) -----------------
bestP = inf;  best_t1u = NaN; best_g1u = NaN; best_t1d = NaN; best_g1d = NaN;

for itU = 1:numel(t_off)
  for igU = 1:numel(g_off_up)
    % candidate break on up-ramp
    t1u = Tr_up_base/2 + t_off(itU);
    g1u = gmax/2       + g_off_up(igU);
    % bounds (keep at least 1 sample each part; amplitude within [0,gmax])
    t1u = min( max(t1u, dt), Tr_up_base - dt );
    g1u = min( max(g1u, 0),  gmax );

    for itD = 1:numel(t_off)
      for igD = 1:numel(g_off_down)
        % candidate break on down-ramp
        t1d = Tr_down_base/2 + t_off(itD);
        g1d = gmax/2         + g_off_down(igD);
        t1d = min( max(t1d, dt), Tr_down_base - dt );
        g1d = min( max(g1d, 0),  gmax );

        % build and score
        Gx = build_train(t1u,g1u,Tr_up_base, t1d,g1d,Tr_down_base);
        P  = eval_pns(Gx);

        % use <= for stable tie-breaking toward latest/best candidate
        if P <= bestP
          bestP = P;  best_t1u = t1u; best_g1u = g1u; best_t1d = t1d; best_g1d = g1d;
        end
      end
    end
  end
end

fprintf('Best joint: up(t1=%.3f ms, g1=%.3f mT/m), down(t1=%.3f ms, g1=%.3f mT/m), PNS=%.0f%%\n', ...
        1e3*best_t1u, 1e3*best_g1u, 1e3*best_t1d, 1e3*best_g1d, bestP);

% ----------------- Nonlinear refinement with fminsearch (USES SAME BUILDER AS GRID SEARCH, CONSTANT ECHO SPACING) ------------
x0 = [best_t1u, best_g1u, best_t1d, best_g1d];

% Objective uses the SAME builder as grid-search; same clamping policy.
obj = @(x) pns_obj_gridbuilder(x, gmax, dt, Tplat, Nlob, Tr_up_base, Tr_down_base, hw);

opts = optimset('Display','iter','TolX',1e-6,'TolFun',1e-6,'MaxFunEvals',400,'MaxIter',200);
[xopt,fval] = fminsearch(obj, x0, opts);

t1u_opt = xopt(1);  g1u_opt = xopt(2);
t1d_opt = xopt(3);  g1d_opt = xopt(4);

% Build final waveform with SAME builder
Gx_final = build_train(t1u_opt,g1u_opt,Tr_up_base, t1d_opt,g1d_opt,Tr_down_base);

Pfinal = max( sqrt(sum( safe_gwf_to_pns([Gx_final(:) zeros(numel(Gx_final),2)], ...
                                 zeros(numel(Gx_final),1), dt, hw, 1 ).^2, 2)) );
fprintf('Refined: up(t1=%.3f ms, g1=%.3f mT/m), down(t1=%.3f ms, g1=%.3f mT/m), PNS=%.0f%%\n', ...
        1e3*t1u_opt, 1e3*g1u_opt, 1e3*t1d_opt, 1e3*g1d_opt, Pfinal);

% Time & slew
t    = (0:numel(Gx_final)-1)*dt;    
t_ms = t*1e3;
Sx   = diff(Gx_final)/dt;           
tS   = t(1:end-1)+dt/2;  
tS_ms = tS*1e3;

% ----------------- Plots -----------------
figure('Color','w');

subplot(4,1,1);
plot(t_ms, Gx_final, 'b', 'LineWidth', 1.3); hold on; grid on
yline( gmax, '--k','g_{max}'); yline(-gmax,'--k');
xlabel('Time (ms)'); ylabel('G_x (T/m)');
title('EPI G_x with two-slope asymmetric ramps (grid + fminsearch on same builder)');

subplot(4,1,2);
plot(tS_ms, Sx, 'r', 'LineWidth', 1.3); hold on; grid on
xlabel('Time (ms)'); ylabel('S_x (T/m/s)');
title('Slew rate of final G_x');

pns = safe_gwf_to_pns([Gx_final(:) zeros(numel(Gx_final),2)], zeros(numel(Gx_final),1), dt, hw, 1);
t_pns_ms = (0:size(pns,1)-1) * dt * 1e3;
pns_norm = sqrt(sum(pns.^2,2));

subplot(4,1,3); hold on; grid on
plot(t_pns_ms, pns(:,1), 'Color',[0.85 0.33 0.10],'LineWidth',1.5,'DisplayName','X');
plot(t_pns_ms, pns(:,2), 'Color',[0 0.45 0.74],   'LineWidth',1.5,'DisplayName','Y');
plot(t_pns_ms, pns(:,3), 'Color',[0.47 0.67 0.19],'LineWidth',1.5,'DisplayName','Z');
plot(t_pns_ms, pns_norm, 'k',                      'LineWidth',1.7,'DisplayName','norm');
xlabel('Time (ms)'); ylabel('PNS (%)');
title(sprintf('SAFE PNS (max norm = %0.0f%%)', max(pns_norm)));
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

function P = pns_obj_gridbuilder(x, gmax, dt, Tplat, Nlob, Tr_up_base, Tr_down_base, hw)
    % Clamp like the grid-search
    t1u = min( max(x(1), dt),           Tr_up_base  - dt );
    g1u = min( max(x(2), 0),            gmax );
    t1d = min( max(x(3), dt),           Tr_down_base - dt );
    g1d = min( max(x(4), 0),            gmax );

    % Same builder as grid-search
    Gx = build_epi_train_two_slope(gmax, dt, Tplat, Nlob, t1u,g1u,Tr_up_base, t1d,g1d,Tr_down_base);

    % SAFE PNS max-norm
    pns = safe_gwf_to_pns([Gx(:) zeros(numel(Gx),2)], zeros(numel(Gx),1), dt, hw, 1);
    P = max( sqrt(sum(pns.^2,2)) );
end

%% ----------------- Convolutional Model Response -----------------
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

subplot(4,1,4);
plot(tS_ms, Rx, 'm','LineWidth',1.8); grid on; hold on;
[max_Rx, max_idx] = max(Rx); max_time = tS_ms(max_idx);
plot(max_time, max_Rx, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('Time (ms)'); ylabel('R_x(t) (a.u.)'); title(sprintf('Response R_x(t) - Max: %.3f', max_Rx));