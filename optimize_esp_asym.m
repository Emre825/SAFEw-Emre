%% Shortest-ESP asymmetric slew search

% ----------------- Parameters -----------------
gmax  = 0.2;          % T/m
dt    = 10e-6;          % s
Nlob  = 8;              % integer
Tplat = 1e-3;           % s
smax  = 200;            % T/m/s cap
hw    = safe_hardware_CimaX(); 

% Search settings
tolP    = 0.49;                                % |PNS-100| tolerance
r_grid  = logspace(log10(0.2), log10(5), 81);  % s_up/s_down ratios, this captures almost every physically reasonable asymmetry 
                                               % without wasting time on extreme or unrealistic ratios 
                                               % (e.g., 0.01 or 100, which would violate slew limits or make waveforms too unbalanced).
                                               % It creates 41 ratio values between 0.2 and 5
                                               % Smaller number (e.g., 21) → faster but coarser.
                                               % Larger number (e.g., 81) → slower but finer PNS–ESP mapping.
max_it  = 40;                                  % bisection iters

% ----------------- Search init -----------------
result = struct('s_up',NaN,'s_down',NaN,'Tr_up',NaN,'Tr_down',NaN, ...
                'ESP',Inf,'PNS_max',NaN,'r_best',NaN);

% ----------------- Outer sweep over asymmetry r -----------------
for r = r_grid
    % Feasible upper bound for alpha before slews hit smax
    alpha_hi = min(smax, smax/r);
    if alpha_hi <= 0, continue; end

    % Bracket: alpha_lo ~ 0 (low PNS), alpha_hi = capped max
    alpha_lo = 0;
    [P_hi, ESP_hi, pack_hi] = eval_PNS_at_alpha(r, alpha_hi, gmax, dt, Nlob, Tplat, smax, hw);
    if P_hi < 100 - tolP
        % Even at cap we cannot reach 100% → infeasible r
        continue
    end

    % Bisection to find smallest alpha hitting 100% PNS
    a_lo = alpha_lo; a_hi = alpha_hi;
    best_pack = pack_hi; best_esp = ESP_hi; best_P = P_hi;
    for it = 1:max_it
        a_mid = 0.5*(a_lo + a_hi);
        [P_mid, ESP_mid, pack_mid] = eval_PNS_at_alpha(r, a_mid, gmax, dt, Nlob, Tplat, smax, hw);

        if P_mid >= 100 - tolP
            a_hi = a_mid; best_pack = pack_mid; best_esp = ESP_mid; best_P = P_mid;
        else
            a_lo = a_mid;
        end

        if abs(a_hi - a_lo) < 1e-12, break; end
    end

    % Keep global minimum ESP
    if best_esp < result.ESP
        result.s_up    = best_pack.s_up;
        result.s_down  = best_pack.s_down;
        result.Tr_up   = best_pack.Tr_up;
        result.Tr_down = best_pack.Tr_down;
        result.ESP     = best_esp;
        result.PNS_max = best_P;
        result.r_best  = r;
    end
end

% ----------------- Print results -----------------
if isfinite(result.ESP)
    fprintf('Best asymmetric slews (Smax=%.1f T/m/s):\n', smax);
    fprintf('  s_up   = %.2f T/m/s,  s_down = %.2f T/m/s,  r = %.3f\n', ...
            result.s_up, result.s_down, result.r_best);
    fprintf('  Tr_up  = %.3f ms,     Tr_down= %.3f ms\n', ...
            1e3*result.Tr_up, 1e3*result.Tr_down);
    fprintf('  ESP    = %.3f ms  (target PNS ≈ 100%%, got %.1f%%)\n', ...
            1e3*result.ESP, result.PNS_max);
else
    fprintf('No feasible solution reached PNS≈100%% under Smax=%.1f T/m/s.\n', smax);
end

% ================= Local helpers =================
function [PNSmax, ESP, pack] = eval_PNS_at_alpha(r, alpha, gmax, dt, Nlob, Tplat, smax, hw)
    s_up   = min(r*alpha, smax);     % T/m/s
    s_down = min(alpha,    smax);     % T/m/s
    s_up   = max(s_up,   eps);
    s_down = max(s_down, eps);

    Tr_up   = snap_time(gmax/s_up,   dt);  % s (snapped to dt)
    Tr_down = snap_time(gmax/s_down, dt);  % s

    Gx = build_epi_train_single_slope(gmax, dt, Tplat, Nlob, Tr_up, Tr_down);

    pns = safe_gwf_to_pns([Gx(:) zeros(numel(Gx),2)], zeros(numel(Gx),1), dt, hw, 1);
    PNSmax = max( sqrt(sum(pns.^2,2)) );    % %
    ESP = Tr_up + Tplat + Tr_down;          % s

    pack = struct('s_up',s_up,'s_down',s_down,'Tr_up',Tr_up,'Tr_down',Tr_down);
end

function Tq = snap_time(T, dt)
    n  = max(1, round(T/dt));
    Tq = n*dt;
end

function Gx = build_epi_train_single_slope(gmax, dt, Tplat, Nlob, Tr_up, Tr_down)
    nu = max(1, round(Tr_up/dt));
    nd = max(1, round(Tr_down/dt));
    up   = linspace(0,    gmax, nu+1);
    plat = gmax * ones(1, max(0, round(Tplat/dt)));
    down = linspace(gmax, 0,    nd+1);
    lobe = [up, plat, down];

    Gx = [];
    for k = 1:Nlob
        lob = (-1)^k * lobe;            % start negative
        if isempty(Gx), Gx = lob; else, Gx = [Gx, lob(2:end)]; end
    end
    Gx = min(max(Gx, -gmax), gmax);     % clip after snapping
end
