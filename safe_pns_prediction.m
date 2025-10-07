% Load the saved waveform
load('epi_gradient_waveform.mat');  % gives gwf, rf, dt generated

% Load a hardware model (can use example)
hw = safe_example_hw_peripheral(); % built-in hw

% Run SAFE prediction
% pns = safe_gwf_to_pns(gwf, rf, dt, hw, 1); % predicts the pns of gwf 

% Plot results
% safe_plot(pns, dt); % plots the predicted pns

% -------------------------------------

% Assume you already have: gwf [N x 3], dt (s), and hw = safe_example_hw_peripheral();
% If you only have Gx and Gy, set Gz = zeros(N,1):
% gwf = [Gx(:), Gy(:), zeros(size(Gx(:)))];

[comp, out] = safe_pns_components(gwf, dt, hw);

t_ms  = (0:size(gwf,1)-1) * dt * 1e3;

figure('Color','w');

% --- All filter lines (X and Y) ---
subplot(2,1,1); hold on; grid on;
% Distinct colors for each filter path
if isfield(comp,'x')
    plot(t_ms, comp.x.s1, 'Color',[0.85 0.33 0.10], 'LineWidth', 1.8, 'DisplayName','X-\tau_1'); % orange
    plot(t_ms, comp.x.s2, 'Color',[0.93 0.69 0.13], 'LineWidth', 1.8, 'DisplayName','X-\tau_2'); % yellow
    plot(t_ms, comp.x.s3, 'Color',[0.49 0.18 0.56], 'LineWidth', 1.8, 'DisplayName','X-\tau_3'); % purple
end
% (Uncomment if you also have Y and Z)
% if isfield(comp,'y')
%     plot(t_ms, comp.y.s1, 'Color',[0 0.45 0.74], 'LineWidth', 1.8, 'DisplayName','Y-\tau_1');   % blue
%     plot(t_ms, comp.y.s2, 'Color',[0.47 0.67 0.19], 'LineWidth', 1.8, 'DisplayName','Y-\tau_2'); % green
%     plot(t_ms, comp.y.s3, 'Color',[0.30 0.75 0.93], 'LineWidth', 1.8, 'DisplayName','Y-\tau_3'); % cyan
% end
% if isfield(comp,'z')
%     plot(t_ms, comp.z.s1, 'b-' , 'DisplayName','Z-\tau_1');
%     plot(t_ms, comp.z.s2, 'b--', 'DisplayName','Z-\tau_2');
%     plot(t_ms, comp.z.s3, 'b:',  'DisplayName','Z-\tau_3');
% end
xlabel('Time [ms]'); ylabel('Filter contribution [%]');
title('SAFE filter outputs per axis (scaled)'); legend('Location','best');
legend('Location','best');
ylim([0, max([out.pns_norm; eps])*1.1]);

% --- Final PNS per axis + norm (what SAFE normally plots) ---
subplot(2,1,2); hold on; grid on;
plot(t_ms, out.pns_xyz(:,1), 'Color',[0.85 0.33 0.10], 'LineWidth', 1.8, 'DisplayName','X (sum)'); % orange
plot(t_ms, out.pns_xyz(:,2), 'Color',[0 0.45 0.74],    'LineWidth', 1.8, 'DisplayName','Y (sum)'); % blue
plot(t_ms, out.pns_xyz(:,3), 'Color',[0.47 0.67 0.19], 'LineWidth', 1.8, 'DisplayName','Z (sum)'); % green
plot(t_ms, out.pns_norm,     'k',                     'LineWidth', 2.0, 'DisplayName','nrm');     % black
xlabel('Time [ms]'); ylabel('Relative stimulation [%]');
title(sprintf('Predicted PNS (max nrm = %0.0f%%)', max(out.pns_norm)));
legend('Location','best');