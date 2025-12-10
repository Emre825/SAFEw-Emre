%% Shortest ESP with two-slope ramps & asymmetric slews (Convolutional Model)

% ----------------- Inputs -----------------
gmax      = 0.07;          % T/m
dt        = 10e-6;        % s
Nlob      = 8;            % lobes
Tplat     = 1e-3;         % s
smax      = 250;          % T/m/s cap (per segment)
s_up_1    = 118.69;       % T/m/s
s_down_1  = 157.30;       % T/m/s
gs        = 5;            % grid span: 1->3x3, 7->15x15
tolC      = 0.49;          % |ConvResp-100| band => [99, 101]
max_bis   = 40;           % bisection iterations

% Convolutional model params
Rheobase  = 97.0357;      % T/s 
tc        = 226.32e-6;    % s

% ----------------- Outer bisection over alpha -----------------
r = s_up_1 / s_down_1;                     % fixed asymmetry
alpha0  = s_down_1;                        % start at your pair
alpha_hi = min(smax, smax/r);              % max without exceeding smax

[ok_hi, pack_hi] = eval_alpha_conv(alpha_hi, r, gmax, dt, Nlob, Tplat, smax, gs, tolC, Rheobase, tc);
[ok_lo, pack_lo] = eval_alpha_conv(alpha0,  r, gmax, dt, Nlob, Tplat, smax, gs, tolC, Rheobase, tc);
if ~ok_lo, error('Input slews cannot reach conv≈100%% with two-slope grid.'); end

if ok_hi
    best = pack_hi;
else
    a_lo = alpha0; best = pack_lo;   % feasible
    a_hi = alpha_hi;                 % infeasible
    for it = 1:max_bis
        a_mid = 0.5*(a_lo + a_hi);
        [ok_mid, pack_mid] = eval_alpha_conv(a_mid, r, gmax, dt, Nlob, Tplat, smax, gs, tolC, Rheobase, tc);
        if ok_mid, a_lo = a_mid; best = pack_mid; else, a_hi = a_mid; end
        if abs(a_hi - a_lo) < 1e-12, break; end
    end
end

% ----------------- Report -----------------
fprintf('\nShortest ESP (conv model, grid %dx%d, r=%.3f):\n', 2*gs+1, 2*gs+1, r);
fprintf('  s_up   = %.2f T/m/s,  s_down = %.2f T/m/s\n', best.s_up, best.s_down);
fprintf('  Tr_up  = %.3f ms,     Tr_down= %.3f ms,   Tplat= %.3f ms\n', ...
        1e3*best.Tr_up, 1e3*best.Tr_down, 1e3*Tplat);
fprintf('  Breakpoints: up(t1=%.3f ms, g1=%.3f mT/m), down(t1=%.3f ms, g1=%.3f mT/m)\n', ...
        1e3*best.t1u, 1e3*best.g1u, 1e3*best.t1d, 1e3*best.g1d);
fprintf('  ESP = %.3f ms   |   ConvResp_max = %.2f %%   (band [%5.2f, %5.2f])\n\n', ...
        1e3*best.ESP, best.Conv_max, 100-tolC, 100+tolC);

% Build final waveform for inspection
[Gx_final, t_ms] = build_two_slope(gmax, dt, Nlob, Tplat, ...
                                   best.Tr_up, best.t1u, best.g1u, ...
                                   best.Tr_down, best.t1d, best.g1d);

figure('Color','w'); subplot(2,1,1);
plot(t_ms, Gx_final,'b','LineWidth',1.3); grid on;
xlabel('Time (ms)'); ylabel('G_x (T/m)'); title('Final two-slope G_x');

t   = (0:numel(Gx_final)-1)*dt;
Sx  = diff(Gx_final)/dt; 
tS  = t(1:end-1) + dt/2;
subplot(2,1,2); plot(1e3*tS, Sx,'r','LineWidth',1.2); grid on;
yline( smax,'--k','S_{max}'); yline(-smax,'--k');
xlabel('Time (ms)'); ylabel('S_x (T/m/s)'); title('Slew rate');

gwf = [Gx_final(:) zeros(numel(Gx_final),1) zeros(numel(Gx_final),1)];
rf  = zeros(numel(Gx_final),1);
save('epi_gradient_waveform.mat','gwf','rf','dt');

% ======================== Core evaluator (conv model) ========================
function [feasible, pack] = eval_alpha_conv(alpha, r, gmax, dt, Nlob, Tplat, smax, gs, tolC, Rheobase, tc)
    % Slews (preserve ratio, cap)
    s_up   = min(r*alpha, smax);
    s_down = min(alpha,   smax);

    % Ramp times (snapped)
    Tr_up   = max(dt, round((gmax/s_up)/dt)*dt);
    Tr_down = max(dt, round((gmax/s_down)/dt)*dt);

    % Grid around midpoints
    n_up   = max(2, round(Tr_up/dt));
    n_down = max(2, round(Tr_down/dt));
    dg_up   = gmax / n_up;
    dg_down = gmax / n_down;
    t_off   = (-gs:gs) * dt;
    g_off_up   = (-gs:gs) * dg_up;
    g_off_down = (-gs:gs) * dg_down;

    best = []; best_abs_err = inf; bestC = NaN;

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

            % Build waveform
            Gx = build_two_slope(gmax, dt, Nlob, Tplat, Tr_up, t1u, g1u, Tr_down, t1d, g1d);

            % Convolutional response (time-aligned to midpoints)
            t   = (0:numel(Gx)-1)*dt;
            Sx  = diff(Gx)/dt;
            tS  = t(1:end-1) + dt/2;
            Rx  = conv_response_loop(Sx, tS, Rheobase, tc);
            C   = 100*max(Rx);   % percent of threshold

            abs_err = abs(C - 100);
            if abs_err <= tolC && abs_err < best_abs_err
                best_abs_err = abs_err; bestC = C;
                best = struct('t1u',t1u,'g1u',g1u,'t1d',t1d,'g1d',g1d);
                if best_abs_err < 1e-6, break; end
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
                      'ESP',Tr_up + Tplat + Tr_down,'Conv_max',bestC);
    else
        pack = struct();
    end
end

% ======================== Convolutional model ========================
function Rx = conv_response_loop(Sx, t, Rheobase, tc)
    N = numel(Sx);
    Rx = zeros(1,N);
    Rx(1) = 0;
    for i = 2:N
        theta  = t(1:i);
        k      = tc ./ (tc + t(i) - theta).^2;
        k(t(i) - theta <= 0) = 0;
        Rx(i)  = (1/Rheobase) * trapz(theta, Sx(1:i).*k);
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