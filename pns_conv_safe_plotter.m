load('epi_gradient_waveform.mat');  % gives gwf, rf, dt
hw = safe_hardware_W60SC72(); 
[comp, out] = safe_pns_components(gwf, dt, hw);

Rx_pct = abs(100 * Rx);

default_colors = get(groot, 'defaultAxesColorOrder');
plot_color = default_colors(1, :); 
tex_color_str = sprintf('\\color[rgb]{%.3f,%.3f,%.3f}', plot_color);

%lightness_factor = 0.5; % 50% lighter
%light_plot_color = plot_color + ([1, 1, 1] - plot_color) * lightness_factor;

% ----- Plot -----
figure('Color','w'); 
ax = gca; % Get the current axes handle
hold(ax, 'on');

% Left Y: gradient waveform
yyaxis(ax, 'left');
plot(ax, t_ms, Gx*1000, 'k','LineWidth',1.6,'HandleVisibility','off');

% Find and plot points where slew rate changes
S2x_raw = diff(Sx); % Second derivative (identifies "corners")
% Find indices where the second derivative is non-zero (i.e., slew changes)
% Add a small tolerance for floating point noise
tolerance = 1e-9;
if isempty(tolerance) || tolerance == 0, tolerance = 1e-9; end % Handle case of zero slew
change_indices = find(abs(S2x_raw) > tolerance) + 1; % +1 to align with Gx/t_ms
% Plot these points as black dots
plot(ax, t_ms(change_indices), Gx(change_indices)*1000, 'k.', 'MarkerSize', 15, 'HandleVisibility', 'off');

ylabel(ax, 'G[mT/m]');
ax.YAxis(1).Color = 'k';

% Right Y: SAFE filters (%) + scaled convolutional response
yyaxis(ax, 'right');
yline(ax, 100, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
plot(ax, t_ms, out.pns_norm, '-', 'Color', plot_color, 'LineWidth', 2.0, 'DisplayName', sprintf('%sSAFE (max: %.0f%%)', tex_color_str, max(out.pns_norm)));
plot(ax, tS_ms, Rx_pct, '--', 'Color', plot_color, 'LineWidth', 1.6, 'DisplayName', sprintf('%sCONV (max: %.0f%%)', tex_color_str, max(Rx_pct)));
%plot(ax, t_ms, comp.x.s1, '-', 'Color', light_plot_color, 'LineWidth', 1.0, 'HandleVisibility', 'off');
%plot(ax, t_ms, comp.x.s2, '-', 'Color', light_plot_color, 'LineWidth', 1.0, 'HandleVisibility', 'off');
%plot(ax, t_ms, comp.x.s3, '-', 'Color', light_plot_color, 'LineWidth', 1.0, 'HandleVisibility', 'off'); 
ylabel(ax, 'PNS metric (%100 indicates stim.)');
ymax = 200;
ymin = 0;
ylim(ax, [ymin, ymax]);
xlabel(ax, 'time[ms]');
legend(ax, 'Location','best', 'Orientation', 'horizontal');
ax.YAxis(2).Color = plot_color;

set(ax, 'FontSize', 15, 'FontWeight', 'bold', 'LineWidth', 1.2);
