S = load('epi_gradient_waveform.mat');
Gx = S.gwf(:,1).';
dt = S.dt;

t   = (0:numel(Gx)-1)*dt;           % s
Sx  = diff(Gx)/dt;                  % T/m/s
tS  = t(1:end-1) + dt/2;            % s
tS_ms = tS * 1e3;                   % ms

Rheobase = 97.0357;                 % T/s
tc       = 452.64e-6;               % s

N  = numel(Sx);
Rx = zeros(1,N);
Rx(1)=0;
for i = 2:N
    theta     = tS(1:i);
    k         = tc ./ (tc + tS(i) - theta).^2;
    k(tS(i) - theta <= 0) = 0;
    integrand = Sx(1:i) .* k;
    Rx(i)     = (1/Rheobase) * trapz(theta, integrand);
end

% --- Plots ---
figure('Color','w');
subplot(2,1,1);
plot(1e3*tS, Sx, 'LineWidth',1.3); grid on;
xlabel('Time (ms)'); ylabel('S_x (T/m/s)'); title('Slew rate S_x');

subplot(3,1,3);
plot(tS_ms, Rx, 'm','LineWidth',1.8); grid on; hold on;
[max_Rx, max_idx] = max(Rx); max_time = tS_ms(max_idx);
plot(max_time, max_Rx, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('Time (ms)'); ylabel('R_x(t) (a.u.)'); title(sprintf('Response R_x(t) - Max: %.3f', max_Rx));