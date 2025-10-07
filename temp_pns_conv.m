load('epi_gradient_waveform.mat');  % gwf, rf, dt
hw = safe_example_hw_peripheral();

% SAFE (filters + norm)
[comp, out] = safe_pns_components(gwf, dt, hw);

Rx_pct    = 100 * Rx;

% ----- Plot -----
figure('Color','w'); hold on;

% Left Y: gradient waveform
yyaxis left
plot(t_ms, Gx_final, 'k','LineWidth',1.6,'DisplayName','G_x');
yline( gmax,  '--k','g_{max}','HandleVisibility','off');
yline(-gmax,  '--k','-g_{max}','HandleVisibility','off');
ylabel('G_x (T/m)');

% Right Y: SAFE filters (%) + scaled convolutional response
yyaxis right
ax = gca; ax.LineStyleOrder = {'-'};    % prevent dashed cycling
plot(t_ms, comp.x.s1, 'Color',[0.85 0.33 0.10], 'LineWidth',1.2,'DisplayName','X-\tau_1');
plot(t_ms, comp.x.s2, 'Color',[0.93 0.69 0.13], 'LineWidth',1.2,'DisplayName','X-\tau_2');
plot(t_ms, comp.x.s3, 'Color',[0.49 0.18 0.56], 'LineWidth',1.2,'DisplayName','X-\tau_3');
plot(tS_ms, Rx_pct,   'm','LineWidth',1.6,       'DisplayName','R_x (scaled to %)');

ylabel('SAFE filters and R_x (%, scaled)');
ymax = 220;
ymin = -220;
ylim([ymin, ymax]);

xlabel('Time (ms)');
title(sprintf('G_x, SAFE X-filter contributions (max nrm = %0.0f%%) and convolutional response (max: %0.0f%%)', max(out.pns_norm), max(Rx_pct)));
legend('Location','best');