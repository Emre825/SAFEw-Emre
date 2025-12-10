%% Shortest-ESP asymmetric slew search (Convolutional Model)

% -------- Params --------
gmax  = 0.2;          % T/m
dt    = 10e-6;         % s
Nlob  = 8;             % integer
Tplat = 1e-3;          % s
smax  = 200;           % T/m/s
tolR  = 0.49;          % |Resp-100| tolerance
r_grid  = logspace(log10(0.2), log10(5), 81);
max_it  = 40;

% Convolutional model
Rheobase = 104.7455;       % T/s
tc       = 184.79e-6;     % s

% -------- Search init --------
result = struct('s_up',NaN,'s_down',NaN,'Tr_up',NaN,'Tr_down',NaN, ...
                'ESP',Inf,'Resp_max',NaN,'r_best',NaN);

% -------- Outer sweep over asymmetry r --------
for r = r_grid
    alpha_hi = min(smax, smax/r);
    if alpha_hi <= 0, continue; end

    alpha_lo = 0;
    [R_hi, ESP_hi, pack_hi] = eval_CONV_at_alpha(r, alpha_hi, gmax, dt, Nlob, Tplat, smax, Rheobase, tc);
    if R_hi < 100 - tolR
        continue
    end

    a_lo = alpha_lo; a_hi = alpha_hi;
    best_pack = pack_hi; best_esp = ESP_hi; best_R = R_hi;

    for it = 1:max_it
        a_mid = 0.5*(a_lo + a_hi);
        [R_mid, ESP_mid, pack_mid] = eval_CONV_at_alpha(r, a_mid, gmax, dt, Nlob, Tplat, smax, Rheobase, tc);

        if R_mid >= 100 - tolR
            a_hi = a_mid; best_pack = pack_mid; best_esp = ESP_mid; best_R = R_mid;
        else
            a_lo = a_mid;
        end
        if abs(a_hi - a_lo) < 1e-12, break; end
    end

    if best_esp < result.ESP
        result.s_up    = best_pack.s_up;
        result.s_down  = best_pack.s_down;
        result.Tr_up   = best_pack.Tr_up;
        result.Tr_down = best_pack.Tr_down;
        result.ESP     = best_esp;
        result.Resp_max= best_R;
        result.r_best  = r;
    end
end

% -------- Print --------
if isfinite(result.ESP)
    fprintf('Best asymmetric slews (Smax=%.1f T/m/s):\n', smax);
    fprintf('  s_up   = %.2f T/m/s,  s_down = %.2f T/m/s,  r = %.3f\n', ...
            result.s_up, result.s_down, result.r_best);
    fprintf('  Tr_up  = %.3f ms,     Tr_down= %.3f ms\n', ...
            1e3*result.Tr_up, 1e3*result.Tr_down);
    fprintf('  ESP    = %.3f ms  (target conv ≈ 100%%, got %.1f%%)\n', ...
            1e3*result.ESP, result.Resp_max);
else
    fprintf('No feasible solution reached conv≈100%% under Smax=%.1f T/m/s.\n', smax);
end

% ================= Local helpers =================
function [RespMaxPct, ESP, pack] = eval_CONV_at_alpha(r, alpha, gmax, dt, Nlob, Tplat, smax, Rheobase, tc)
    s_up   = min(r*alpha, smax);
    s_down = min(alpha,    smax);
    s_up   = max(s_up,   eps);
    s_down = max(s_down, eps);

    Tr_up   = snap_time(gmax/s_up,   dt);
    Tr_down = snap_time(gmax/s_down, dt);

    Gx = build_epi_train_single_slope(gmax, dt, Tplat, Nlob, Tr_up, Tr_down);

    % Slew (T/m/s). If your conv model expects T/s, apply your scaling here.
    t    = (0:numel(Gx)-1) * dt;    % s
    Sx   = diff(Gx) / dt;           % T/m/s
    tS   = t(1:end-1) + dt/2;       % midpoint times for derivative

    Rx = conv_response(Sx, tS, Rheobase, tc);  % normalized; 1.0 == threshold
    RespMaxPct = 100*max(Rx);                  % percent of threshold

    ESP = Tr_up + Tplat + Tr_down;

    pack = struct('s_up',s_up,'s_down',s_down,'Tr_up',Tr_up,'Tr_down',Tr_down);
end

function Rx = conv_response(Sx, t, Rheobase, tc)
    N = numel(Sx);
    Rx = zeros(1,N);
    for i = 2:N
        theta  = t(1:i);
        k      = tc ./ (tc + t(i) - theta).^2;
        k(t(i) - theta <= 0) = 0;
        Rx(i)  = (1/Rheobase) * trapz(theta, Sx(1:i).*k);
    end
    Rx(1) = 0;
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
        lob = (-1)^k * lobe;           % start negative
        if isempty(Gx), Gx = lob; else, Gx = [Gx, lob(2:end)]; end
    end
    Gx = min(max(Gx, -gmax), gmax);
end