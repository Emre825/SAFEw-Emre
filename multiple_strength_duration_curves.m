% Plot 2x3 Grid of S-D vs. Hardware Limits
%
% This script plots a 2x3 grid (6 total) of linearly fitted
% strength-duration (S-D) curves against their respective gradient hardware limits.
%% --- User Inputs (6 Sets) ---

% --- Plot 1 Inputs --- CimaX-X axis
G_data_all{1} = [46, 61, 77, 91.7, 108.375, 124, 140.875, 156, 171.1, 186.4]; % (mT/m)
ts_data_all{1} = [0.25, 0.4, 0.55, 0.70, 0.85, 1, 1.15, 1.30, 1.45, 1.60]; % (ms)
grad_lim_all(1) = 200;  % Max Gradient Strength (mT/m)
s_lim_all(1) = 200;  % Max Slew Rate (T/m/s)
Rheobase_display_all(1) = 104.7455; % (T/s)
tc_display_all(1) = 0.18479; % (ms)

% --- Plot 2 Inputs --- CimaX-Y axis
G_data_all{2} = [37, 47, 56.65, 65.8, 74.375, 84, 93.725, 101.4, 111.65, 120.8, 131.25, 140.6, 149.65, 158.4, 168.025]; % (mT/m)
ts_data_all{2} = [0.25, 0.4, 0.55, 0.70, 0.85, 1, 1.15, 1.30, 1.45, 1.6, 1.75, 1.9, 2.05, 2.2, 2.35]; % (ms)
grad_lim_all(2) = 200;  % (mT/m)
s_lim_all(2) = 200;     % (T/m/s)
Rheobase_display_all(2) = 62.1887; % (T/s)
tc_display_all(2) = 0.3512; % (ms)

% --- Plot 3 Inputs --- CimaX-Z axis
G_data_all{3} = [47.25, 64, 79.75, 94.5, 109.225, 124, 139.725, 154.7, 168.2, 183.2]; % (mT/m)
ts_data_all{3} = [0.25, 0.4, 0.55, 0.70, 0.85, 1, 1.15, 1.30, 1.45, 1.60]; % (ms)
grad_lim_all(3) = 200;  % (mT/m)
s_lim_all(3) = 200;     % (T/m/s)
Rheobase_display_all(3) = 100.1273; % (T/s)
tc_display_all(3) = 0.2381; % (ms)

% --- Plot 4 Inputs --- W60_SC72-X axis
G_data_all{4} = [46.5, 61, 75, 89.6, 104.125, 119, 133.975]; % (mT/m)
ts_data_all{4} = [0.25, 0.4, 0.55, 0.70, 0.85, 1, 1.15]; % (ms)
grad_lim_all(4) = 135;  % (mT/m)
s_lim_all(4) = 250;     % (T/m/s)
Rheobase_display_all(4) = 97.0357; % (T/s)
tc_display_all(4) = 0.22632; % (ms)

% --- Plot 5 Inputs --- W60_SC72-Y axis
G_data_all{5} = [43, 57, 69.5, 82.6, 97.325, 110, 125.925]; % (mT/m)
ts_data_all{5} = [0.25, 0.4, 0.55, 0.70, 0.85, 1, 1.15]; % (ms)
grad_lim_all(5) = 135;  % (mT/m)
s_lim_all(5) = 250;     % (T/m/s)
Rheobase_display_all(5) = 91.0952; % (T/s)
tc_display_all(5) = 0.2180; % (ms)

% --- Plot 6 Inputs --- W60_SC72-Z axis
G_data_all{6} = [46.5, 61, 75.55, 90.3, 105.825, 121]; % (mT/m)
ts_data_all{6} = [0.25, 0.4, 0.55, 0.70, 0.85, 1]; % (ms)
grad_lim_all(6) = 135;  % (mT/m)
s_lim_all(6) = 250;     % (T/m/s)
Rheobase_display_all(6) = 99.3762; % (T/s)
tc_display_all(6) = 0.2139; % (ms)

%% --- Main Figure Setup ---
figure('WindowState', 'maximized'); % Create a new, maximized figure window

tl = tiledlayout(2, 13);
tl.TileSpacing = 'compact';
tl.Padding = 'compact';

plot_tile_indices = [2, 6, 10, 15, 19, 23];
plot_tile_spans = [1, 4];

% Arrays to hold plot handles for the legend
p_plots = gobjects(1, 2); % We only need 2 handles for the legend

%% --- Plotting Loop (1 to 6) ---
for i = 1:6
    % --- Get Data for this subplot ---
    G_data = G_data_all{i};
    ts_data = ts_data_all{i};
    grad_lim = grad_lim_all(i);
    s_lim = s_lim_all(i);
    Rheobase_display = Rheobase_display_all(i);
    tc_display = tc_display_all(i);

    % --- 1. Hardware Limit Curve Calculation ---
    slope_ramp = s_lim; % in mT/m / ms
    t_rise = grad_lim / slope_ramp; % (ms)
    ts_max_plot = max([ts_data, t_rise]) * 1.2;
    ts_plot_vector = linspace(0, ts_max_plot, 200);
    G_hw_limit = zeros(size(ts_plot_vector));
    ramp_indices = ts_plot_vector <= t_rise;
    G_hw_limit(ramp_indices) = slope_ramp * ts_plot_vector(ramp_indices);
    flat_indices = ts_plot_vector > t_rise;
    G_hw_limit(flat_indices) = grad_lim;

    % --- 2. Strength-Duration (S-D) Curve Linear Fit ---
    p = polyfit(ts_data, G_data, 1);
    G_fit = polyval(p, ts_plot_vector);
    
    % --- 3. Plotting (in the correct tile) ---
    tile_idx = plot_tile_indices(i);
    ax = nexttile(tile_idx, plot_tile_spans);
    hold(ax, 'on');

    % Plot 1: The fitted S-D curve
    if i == 1
        p_plots(1) = plot(ax, ts_plot_vector, G_fit, 'b-', 'LineWidth', 2, 'DisplayName', 'S-D Curve (Linear Fit)');
    else
        plot(ax, ts_plot_vector, G_fit, 'b-', 'LineWidth', 2, 'HandleVisibility', 'off');
    end

    % Plot 2: The hardware limit curve
    if i == 1
        p_plots(2) = plot(ax, ts_plot_vector, G_hw_limit, 'k--', 'LineWidth', 2, 'DisplayName', 'Hardware Limit');
    else
        plot(ax, ts_plot_vector, G_hw_limit, 'k--', 'LineWidth', 2, 'HandleVisibility', 'off');
    end

    % --- Plot original data points as dots ---
    plot(ax, ts_data, G_data, 'b.', 'MarkerSize', 18, 'HandleVisibility', 'off');
    xl = xlabel(ax, 'time[ms]', 'FontSize', 16, 'FontWeight','bold');
    %if i == 1 || i == 4
    %    yl = ylabel(ax, 'mT/m', 'FontSize', 14, 'FontWeight', 'bold');
    %end
    grid(ax, 'on');

    % --- 5. Add Text Annotations (to each subplot) ---
    str_rheo = sprintf('Rh = %.1f mT/m', Rheobase_display * tc_display);
    str_tc = sprintf('tc = %.2f ms', tc_display);
    str_combined = {str_rheo, str_tc};
    text(ax, 0.95, 0.95, str_combined, ...
         'Units', 'normalized', ...
         'HorizontalAlignment', 'right', ...
         'VerticalAlignment', 'top', ...
         'BackgroundColor', 'w', ...
         'EdgeColor', 'k', ...
         'FontSize', 12, 'FontWeight','bold');

    % --- 6. Add Subplot Titles ---
    if i <= 3
        if i == 1
            title(ax, 'CimaX-X', 'FontSize', 16);
        end
        if i == 2
            title(ax, 'CimaX-Y', 'FontSize', 16);
        end
        if i == 3
            title(ax, 'CimaX-Z', 'FontSize', 16);
        end
    end
    if (i > 3) && (i <= 6)
        if i == 4
            title(ax, 'SC72-X', 'FontSize', 16);
        end
        if i == 5
            title(ax, 'SC72-Y', 'FontSize', 16);
        end
        if i == 6
            title(ax, 'SC72-Z', 'FontSize', 16);
        end
    end

    % --- 7. Axis properties ---
    set(ax, 'FontSize', 14);
    hold(ax, 'off');
end

%% --- Unify Y-axis for CimaX plots ---
cim_axes = [nexttile(plot_tile_indices(1)), nexttile(plot_tile_indices(2)), nexttile(plot_tile_indices(3))]; 
max_ylim = 0;
for ax = cim_axes
    yl = ylim(ax);
    if yl(2) > max_ylim
        max_ylim = yl(2);
    end
end
% Set all CimaX plots to the same max y-limit
for ax = cim_axes
    ylim(ax, [0, max_ylim]);
end

% Row 1 Label
ax_r1 = nexttile(1, [1 1]); % Tile 1, spans 1 row, 1 col
text(ax_r1, 0.5, 0.5, 'CimaX', 'FontSize', 18, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Rotation', 90);
axis(ax_r1, 'off');
% Row 2 Label
ax_r2 = nexttile(14, [1 1]); % Tile 14 (Row 2, Col 1)
text(ax_r2, 0.5, 0.5, 'SC72SD (W60)', 'FontSize', 18, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Rotation', 90);
axis(ax_r2, 'off');

