%% Inputs
gmax = 0.135;                 % T/m
dt   = 10e-6;                % s
N_trapezoids = 8;            % readout lines
plateau_time = 1e-3;         % s (flat-top)
smax_sym = 200;              % T/m/s -> defines the symmetric ESP
s_lo = 0;                  % T/m/s  (lower bound for up-ramp)
s_hi = 250;                  % T/m/s  (upper bound for down-ramp)

% --- Convolutional Model Parameters ---
Rheobase = 97.0357;       % T/s
tc       = 452.64e-6;      % s 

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

%% Objective: max CONV response for waveform built at (su(alpha), sd(alpha))
obj = @(alpha) conv_for_alpha(alpha, gmax, dt, plateau_time, N_trapezoids, smax_sym, Rheobase, tc);

% 1-D bounded minimization
opts = optimset('Display','iter','TolX',1e-6,'TolFun',1e-6,'MaxFunEvals',10000,'MaxIter',2000);
[alpha_opt, PNS_min] = fminbnd(obj, alpha_lo, alpha_hi, opts);

% Recover optimal slews
s_up_opt = smax_sym/(2*alpha_opt);
s_dn_opt = smax_sym/(2*(1-alpha_opt));

% Build final waveform and report ESP drift due to discretization
[Gx_opt, Tr_up_opt, Tr_dn_opt] = build_epi_train_asym_slew(gmax, dt, plateau_time, N_trapezoids, s_up_opt, s_dn_opt);
ESP_asym = plateau_time + Tr_up_opt + Tr_dn_opt;

% --- MODIFIED: Report CONV (Rx) value ---
fprintf('Optimal slews: s_up=%.3f T/m/s, s_down=%.3f T/m/s\n', s_up_opt, s_dn_opt);
fprintf('PNS_min (CONV) = %.3f, ESP_sym = %.6f ms, ESP_asym = %.6f ms (drift %.3f µs)\n', ...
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
% --- Objective function for CONV model ---
function P = conv_for_alpha(alpha, gmax, dt, plateau_time, N_trap, smax_sym, Rheobase, tc)
    % Map alpha -> slews that keep ESP fixed
    s_up = smax_sym/(2*alpha);
    s_dn = smax_sym/(2*(1-alpha));
    % Build Gx with these slews
    Gx = build_epi_train_asym_slew(gmax, dt, plateau_time, N_trap, s_up, s_dn);
    % --- MODIFIED: Call new conv response function ---
    P = gwf_to_conv_response(Gx, dt, Rheobase, tc);
end

% --- NEW: Helper function to run the convolutional model ---
function max_Rx = gwf_to_conv_response(Gx, dt, Rheobase, tc)
    % Calculate Slew rate (Sx) and its time axis (tS)
    Sx = diff(Gx) / dt;
    t = (0:numel(Gx)-1) * dt;
    tS = t(1:end-1) + dt/2; % midpoint times for derivative
    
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
    % Return the peak absolute value as the cost function
    max_Rx = max(abs(Rx));
end

% --- Helper function to build the waveform ---
function [Gx, Tr_up, Tr_dn] = build_epi_train_asym_slew(gmax, dt, plateau_time, N_trap, s_up, s_dn)
    % Continuous ramp times
    Tr_up = gmax / s_up;
    Tr_dn = gmax / s_dn;
    numelrup = max(1, round(Tr_up/dt));
    up = linspace(0, gmax, numelrup+1);
    numelrdown = max(1, round(Tr_dn/dt));
    down = linspace(gmax, 0, numelrdown+1);
    numelp = max(0, round(plateau_time/dt));
    plat = gmax*ones(1,numelp);
    lobe = [up, plat, down];
    % build alternating train (avoid duplicate endpoints at joins)
    Gx = [];
    for k = 1:N_trap
        lob = (-1)^k * lobe; 
        if isempty(Gx) 
            Gx = lob; 
        else 
            Gx = [Gx, lob(2:end)]; 
        end
    end
end
