load('epi_gradient_waveform.mat');  % gives gwf, rf, dt generated
hw = safe_example_hw_peripheral(); % built-in hw

[comp, out] = safe_pns_components(gwf, dt, hw);
t_ms = (0:size(gwf,1)-1) * dt * 1e3;

figure('Color','w'); hold on;

% ---- Left Y: gradient waveform ----
yyaxis left
plot(t_ms, Gx, 'k','LineWidth',1.8,'DisplayName','G_x');
yline( gmax, '--k','g_{max}','HandleVisibility','off');
yline(-gmax, '--k','-g_{max}','HandleVisibility','off');
ylabel('G_x (T/m)');

% ---- Right Y: SAFE X-axis filter lines (τ1, τ2, τ3) ----
yyaxis right
plot(t_ms, comp.x.s1, 'Color',[0.85 0.33 0.10], 'LineWidth',1.8, 'LineStyle','-', 'DisplayName','X-\tau_1');
plot(t_ms, comp.x.s2, 'Color',[0.93 0.69 0.13], 'LineWidth',1.8, 'LineStyle','-', 'DisplayName','X-\tau_2');
plot(t_ms, comp.x.s3, 'Color',[0.49 0.18 0.56], 'LineWidth',1.8, 'LineStyle','-', 'DisplayName','X-\tau_3');
ylabel('SAFE filter contribution (%)');
ymax = 150;
ymin = min([comp.x.s1(:); comp.x.s2(:); comp.x.s3(:); 0]);
ylim([ymin, ymax]);      

% ---- Labels ----
xlabel('Time (ms)');
title(sprintf('G_x and SAFE X-filter responses (max nrm = %0.0f%%)', max(out.pns_norm)));
legend('Location','best');