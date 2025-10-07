%% Inputs
gmax = 0.2;                 % T/m
dt   = 10e-6;                % s
N_trapezoids = 8;            % readout lines
plateau_time = 1e-3;         % s (flat-top)
smax_sym = 120;              % T/m/s -> defines the symmetric ESP

% search box (slew bounds): s_up in [s_lo, smax_sym], s_down in [smax_sym, s_hi]
s_lo = 20;                  % T/m/s  (lower bound for up-ramp)
s_hi = 220;                  % T/m/s  (upper bound for down-ramp)

% SAFE hardware model
hw = safe_example_hw_peripheral();

%% Derived symmetric timings and ESP
Tr_sym   = gmax / smax_sym;                  % single-ramp time at smax_sym
ESP_sym  = plateau_time + 2*Tr_sym;          % target ESP

% Alpha parameterization ensuring ESP equality
% su = smax_sym/(2*alpha), sd = smax_sym/(2*(1-alpha))
alpha_lo = 0.5;                               % enforces su<=smax_sym and sd>=smax_sym
alpha_hi = min( smax_sym/(2*s_lo), 1 - smax_sym/(2*s_hi) );  % bounds from [s_lo, s_hi]

if ~(alpha_hi > alpha_lo)
    error('No feasible (s_up,s_down) in [%g,%g] with smax_sym=%g.', s_lo, s_hi, smax_sym);
end

%% Objective: max SAFE PNS norm for waveform built at (su(alpha), sd(alpha))
obj = @(alpha) pns_for_alpha(alpha, gmax, dt, plateau_time, N_trapezoids, smax_sym, hw);

% 1-D bounded minimization
opts = optimset('Display','iter','TolX',1e-6,'TolFun',1e-6,'MaxFunEvals',200,'MaxIter',200);
[alpha_opt, PNS_min] = fminbnd(obj, alpha_lo, alpha_hi, opts);

% Recover optimal slews
s_up_opt = smax_sym/(2*alpha_opt);
s_dn_opt = smax_sym/(2*(1-alpha_opt));

% Build final waveform and report ESP drift due to discretization
[Gx_opt, Tr_up_opt, Tr_dn_opt] = build_epi_train_asym_slew(gmax, dt, plateau_time, N_trapezoids, s_up_opt, s_dn_opt);
ESP_asym = plateau_time + Tr_up_opt + Tr_dn_opt;

fprintf('Optimal slews: s_up=%.3f T/m/s, s_down=%.3f T/m/s\n', s_up_opt, s_dn_opt);
fprintf('PNS_min = %.3f%%, ESP_sym = %.6f ms, ESP_asym = %.6f ms (drift %.3f µs)\n', ...
    PNS_min, 1e3*ESP_sym, 1e3*ESP_asym, 1e6*(ESP_asym-ESP_sym));

%% Plot gradient and slew
t    = (0:numel(Gx_opt)-1)*dt;    t_ms  = t*1e3;
Sx   = diff(Gx_opt)/dt;           tS    = t(1:end-1)+dt/2;  tS_ms = tS*1e3;

figure('Color','w');
subplot(2,1,1); hold on; grid on;
plot(t_ms, Gx_opt, 'b','LineWidth',1.3);
yline( gmax, '--k','g_{max}'); yline(-gmax,'--k');
xlabel('Time (ms)'); ylabel('G_x (T/m)');
title(sprintf('Asymmetric EPI G_x (s_\\uparrow=%.0f, s_\\downarrow=%.0f T/m/s)', s_up_opt, s_dn_opt));
legend('G_x','\pm g_{max}','Location','best');

subplot(2,1,2); hold on; grid on;
plot(tS_ms, Sx, 'b','LineWidth',1.3);
yline( s_up_opt,   '--k','+s_{up}');
yline(-s_dn_opt,   '--k','-s_{down}');
xlabel('Time (ms)'); ylabel('S_x (T/m/s)');
title('Slew rate with asymmetric limits');
legend('S_x','+s_{up}','-s_{down}','Location','best');

% ----------------- Save final waveform -----------------
gwf = [Gx_opt(:), zeros(numel(Gx_opt),1), zeros(numel(Gx_opt),1)];
rf  = zeros(numel(Gx_opt),1);
save('epi_gradient_waveform.mat','gwf','rf','dt');

%% ----------------- Local functions -----------------

function P = pns_for_alpha(alpha, gmax, dt, plateau_time, N_trap, smax_sym, hw)
    % Map alpha -> slews that keep ESP fixed
    s_up = smax_sym/(2*alpha);
    s_dn = smax_sym/(2*(1-alpha));
    % Build Gx with these slews
    Gx = build_epi_train_asym_slew(gmax, dt, plateau_time, N_trap, s_up, s_dn);
    % SAFE PNS max-norm (%)
    p = safe_gwf_to_pns([Gx(:) zeros(numel(Gx),2)], zeros(numel(Gx),1), dt, hw, 1);
    P = max( sqrt(sum(p.^2,2)) );
end

function [Gx, Tr_up, Tr_dn] = build_epi_train_asym_slew(gmax, dt, plateau_time, N_trap, s_up, s_dn)
    % Continuous ramp times
    Tr_up = gmax / s_up;
    Tr_dn = gmax / s_dn;

    % Sampled segments
    t_up   = 0:dt:Tr_up;
    t_dn   = 0:dt:Tr_dn;
    t_flat = 0:dt:plateau_time;

    up      = linspace(0, gmax, numel(t_up));
    flat    = gmax*ones(1, numel(t_flat));
    down    = linspace(gmax, 0, numel(t_dn));

    one_trap = [up, flat, down];

    % Alternate sign across readout lines, starting negative
    Gx = [];
    for k = 1:N_trap
        if mod(k,2)==1, lob = -one_trap; else, lob = one_trap; end
        if isempty(Gx), Gx = lob; else, Gx = [Gx, lob]; end
    end
end