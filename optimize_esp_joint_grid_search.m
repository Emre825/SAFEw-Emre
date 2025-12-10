%% Shortest ESP with two-slope ramps & asymmetric slews

% ----------------- Inputs -----------------
gmax      = 0.2;        % T/m
dt        = 10e-6;        % s
Nlob      = 8;            % lobes
Tplat     = 1e-3;         % s
smax      = 200;          % T/m/s cap (per segment)
s_up_1    = 116.6;       % T/m/s
s_down_1  = 121.4;       % T/m/s
gs        = 5;            % grid span: 1->3x3, 7->15x15, change as desired
tolP      = 0.49;         % |PNS-100| feasibility tolerance
max_bis   = 40;           % bisection iterations

% SAFE hardware handle
hw = safe_hardware_CimaX();

% ----------------- Outer bisection over alpha -----------------
r = s_up_1 / s_down_1;                     % keep asymmetry ratio fixed
alpha0  = s_down_1;                        % lower bound: exactly your input slews
alpha_hi = min(smax, smax/r);              % largest scale without exceeding smax

% Feasibility at ends
[ok_hi, pack_hi] = eval_alpha(alpha_hi, r, gmax, dt, Nlob, Tplat, smax, hw, gs, tolP);
[ok_lo, pack_lo] = eval_alpha(alpha0,  r, gmax, dt, Nlob, Tplat, smax, hw, gs, tolP);
if ~ok_lo
    error('Input slews are not feasible to reach PNS≈100%% with two-slope grid.');
end

% If top is feasible, that is the shortest ESP
if ok_hi
    best = pack_hi;
else
    % Find the largest α in [alpha0, alpha_hi] that keeps PNS within [100±tol]
    a_lo = alpha0; best = pack_lo;    % feasible
    a_hi = alpha_hi;                  % infeasible (by check above)
    for it = 1:max_bis
        a_mid = 0.5*(a_lo + a_hi);
        [ok_mid, pack_mid] = eval_alpha(a_mid, r, gmax, dt, Nlob, Tplat, smax, hw, gs, tolP);
        if ok_mid
            % feasible → move lower bound up to get even shorter ESP
            a_lo = a_mid; best = pack_mid;
        else
            % infeasible → reduce α
            a_hi = a_mid;
        end
        if abs(a_hi - a_lo) < 1e-12, break; end
    end
end

% ----------------- Report -----------------
fprintf('\nShortest ESP with two-slope ramps (grid %dx%d, r=%.3f):\n', 2*gs+1, 2*gs+1, r);
fprintf('  s_up   = %.2f T/m/s,  s_down = %.2f T/m/s\n', best.s_up, best.s_down);
fprintf('  Tr_up  = %.3f ms,     Tr_down= %.3f ms,   Tplat= %.3f ms\n', ...
        1e3*best.Tr_up, 1e3*best.Tr_down, 1e3*Tplat);
fprintf('  Breakpoints: up(t1=%.3f ms, g1=%.3f mT/m), down(t1=%.3f ms, g1=%.3f mT/m)\n', ...
        1e3*best.t1u, 1e3*best.g1u, 1e3*best.t1d, 1e3*best.g1d);
fprintf('  ESP = %.3f ms   |   PNS_max = %.2f %%   (band [%5.2f, %5.2f])\n\n', ...
        1e3*best.ESP, best.PNS_max, 100-tolP, 100+tolP);

% Build final waveform for inspection
[Gx_final, t_ms] = build_two_slope(gmax, dt, Nlob, Tplat, ...
                                   best.Tr_up, best.t1u, best.g1u, ...
                                   best.Tr_down, best.t1d, best.g1d);

figure('Color','w'); subplot(2,1,1);
plot(t_ms, Gx_final,'b','LineWidth',1.3); grid on;
xlabel('Time (ms)'); ylabel('G_x (T/m)'); title('Final two-slope G_x');
Sx = diff(Gx_final)/dt; t = (0:numel(Gx_final)-1)*dt; tS = t(1:end-1)+dt/2;
subplot(2,1,2); plot(1e3*tS, Sx,'r','LineWidth',1.2); grid on;
yline( smax,'--k','S_{max}'); yline(-smax,'--k');
xlabel('Time (ms)'); ylabel('S_x (T/m/s)'); title('Slew rate');

gwf = [Gx_final(:) zeros(numel(Gx_final),1) zeros(numel(Gx_final),1)];
rf  = zeros(numel(Gx_final),1);
save('epi_gradient_waveform.mat','gwf','rf','dt');

% ======================== Core evaluator ========================
function [feasible, pack] = eval_alpha(alpha, r, gmax, dt, Nlob, Tplat, smax, hw, gs, tolP)
    % Slews (preserve ratio, cap at smax)
    s_up   = min(r*alpha, smax);
    s_down = min(alpha,   smax);
    % Ramp times (snapped)
    Tr_up   = max(dt, round((gmax/s_up)/dt)*dt);
    Tr_down = max(dt, round((gmax/s_down)/dt)*dt);

    % Grid definitions around midpoints
    n_up   = max(2, round(Tr_up/dt));
    n_down = max(2, round(Tr_down/dt));
    dg_up   = gmax / n_up;
    dg_down = gmax / n_down;
    t_off   = (-gs:gs) * dt;
    g_off_up   = (-gs:gs) * dg_up;
    g_off_down = (-gs:gs) * dg_down;

    % We want a pair with |PNS-100| <= tolP. Among those, pick min |PNS-100|.
    best = []; best_abs_err = inf; bestP = NaN;

    for itU = 1:numel(t_off)
      for igU = 1:numel(g_off_up)
        t1u = min(max(Tr_up/2  + t_off(itU), dt), Tr_up  - dt);
        g1u = min(max(gmax/2   + g_off_up(igU), 0),  gmax);
        for itD = 1:numel(t_off)
          for igD = 1:numel(g_off_down)
            t1d = min(max(Tr_down/2+ t_off(itD), dt), Tr_down- dt);
            g1d = min(max(gmax/2   + g_off_down(igD), 0),  gmax);

            % Per-segment slopes; prune if any exceeds smax
            tu1 = max(dt, round(t1u/dt)*dt);
            tu2 = max(dt, round((Tr_up - t1u)/dt)*dt);
            td1 = max(dt, round(t1d/dt)*dt);
            td2 = max(dt, round((Tr_down - t1d)/dt)*dt);
            su1 = abs(g1u/tu1); su2 = abs((gmax-g1u)/tu2);
            sd1 = abs((gmax-g1d)/td1); sd2 = abs(g1d/td2);
            if any([su1 su2 sd1 sd2] > smax + 1e-12), continue; end

            % Build and evaluate PNS
            Gx = build_two_slope(gmax, dt, Nlob, Tplat, Tr_up, t1u, g1u, Tr_down, t1d, g1d);
            pns = safe_gwf_to_pns([Gx(:) zeros(numel(Gx),1) zeros(numel(Gx),1)], ...
                                  zeros(numel(Gx),1), dt, hw, 1);
            P = max( sqrt(sum(pns.^2,2)) );
            
            % Keep candidates inside band and closest to 100
            abs_err = abs(P - 100);
            if abs_err <= tolP && abs_err < best_abs_err
                best_abs_err = abs_err; bestP = P;
                best = struct('t1u',t1u,'g1u',g1u,'t1d',t1d,'g1d',g1d);
                if best_abs_err < 1e-6, break; end   % early exit if basically exact
            end
          end
        end
        if best_abs_err < 1e-6, break; end
      end
      if best_abs_err < 1e-6, break; end
    end

    feasible = ~isempty(best);
    if feasible
        pack = struct('s_up',s_up,'s_down',s_down, ...
                      'Tr_up',Tr_up,'Tr_down',Tr_down, ...
                      't1u',best.t1u,'g1u',best.g1u,'t1d',best.t1d,'g1d',best.g1d, ...
                      'ESP',Tr_up + Tplat + Tr_down,'PNS_max',bestP);
    else
        pack = struct();
    end
end

% ======================== Two-slope builder ========================
function [Gx, t_ms] = build_two_slope(gmax, dt, Nlob, Tplat, Tr_up, t1u, g1u, Tr_down, t1d, g1d)
    n1u = max(1, round(t1u/dt));        n2u = max(1, round((Tr_up   - t1u)/dt));
    n1d = max(1, round(t1d/dt));        n2d = max(1, round((Tr_down - t1d)/dt));
    nP  = max(0, round(Tplat/dt));

    up1 = linspace(0,    g1u,  n1u+1);
    up2 = linspace(g1u,  gmax, n2u+1);  up2 = up2(2:end);
    dn1 = linspace(gmax, g1d,  n1d+1);
    dn2 = linspace(g1d,  0,    n2d+1);  dn2 = dn2(2:end);
    plat= gmax*ones(1, nP);

    lobe = [up1, up2, plat, dn1, dn2];

    Gx = [];
    for k = 1:Nlob
        lob = (-1)^k * lobe;            % start negative
        if isempty(Gx), Gx = lob; else, Gx = [Gx, lob(2:end)]; end
    end
    Gx = min(max(Gx, -gmax), gmax);

    t = (0:numel(Gx)-1)*dt; t_ms = 1e3*t;
end