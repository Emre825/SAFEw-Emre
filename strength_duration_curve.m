% MATLAB Script: Plot Strength-Duration vs. Hardware Limits
%
% This script plots a linearly fitted strength-duration (S-D) curve 
% against the gradient hardware limits (defined by max slew rate 
% and max gradient strength). It also identifies and marks the
% intersection points, which represent the operating limits of the system.

%% --- User Inputs ---

% S-D curve data (Strength-Duration)
G_data = [166.25, 170.1, 174.8, 178, 182.25, 185.6, 190.65, 194.7, 197.75];  % (mT/m)
%G_data_2 = [112.1, 116.55, 120.75, 125, 129.6, 133.4, 137.95, 141.9, 142.25]; % (mT/m)
ts_data = [0.19, 0.21, 0.23, 0.25, 0.27, 0.29, 0.31, 0.33, 0.35];      % (ms)

% Hardware Limits
grad_lim = 198;  % Max Gradient Strength (mT/m)
s_lim = 900;     % Max Slew Rate (T/m/s) 

% Values to display on the graph
Rheobase_display = 199.2500;  % (T/s)
tc_display = 0.6446;         % (ms) 

%% --- 1. Hardware Limit Curve Calculation ---
slope_ramp = s_lim; % in mT/m / ms
t_rise = grad_lim / slope_ramp; % (ms)
ts_max_plot = max([ts_data, t_rise]) * 1.2;
ts_plot_vector = linspace(0, ts_max_plot, 200); % 200 points for a smooth line
% Calculate the G-limit curve
G_hw_limit = zeros(size(ts_plot_vector));
% Part 1: The ramp portion (G = slew_rate * time)
ramp_indices = ts_plot_vector <= t_rise;
G_hw_limit(ramp_indices) = slope_ramp * ts_plot_vector(ramp_indices);
% Part 2: The flat-top portion (G = grad_lim)
flat_indices = ts_plot_vector > t_rise;
G_hw_limit(flat_indices) = grad_lim;
%% --- 2. Strength-Duration (S-D) Curve Linear Fit ---
% Fit a 1st-degree polynomial (a line) to the S-D data
% G_fit = p(1) * ts + p(2)
p = polyfit(ts_data, G_data, 1);
%p2 = polyfit(ts_data, G_data_2, 1); % --- NEW: Fit for the second curve
% Calculate the fitted S-D line over the new plot vector
G_fit = polyval(p, ts_plot_vector);
%G_fit_2 = polyval(p2, ts_plot_vector); % --- NEW: Calculate the second curve
%% --- 3. Plotting ---
figure; % Create a new figure window
hold on; % Hold the plot to overlay multiple lines
% Plot 1: The fitted S-D curve
plot(ts_plot_vector, G_fit, 'b-', 'LineWidth', 2, 'DisplayName', 'S-D Curve 1 (Linear Fit)');
% --- NEW: Plot the second S-D curve ---
%plot(ts_plot_vector, G_fit_2, 'b--', 'LineWidth', 2, 'DisplayName', 'S-D Curve 2 (Linear Fit)');
% Plot 2: The hardware limit curve
plot(ts_plot_vector, G_hw_limit, 'r--', 'LineWidth', 2, 'DisplayName', 'Hardware Limit');
% Plot 3: The original data points
% plot(ts_data, G_data, 'gx', 'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', 'Original Data');
% Add labels and style
title('Strength-Duration vs. Hardware Limits', 'FontSize', 22, 'FontWeight','bold');
xlabel('time (ms)', 'FontSize', 20, 'FontWeight','bold');
ylabel('grad (mT/m)', 'FontSize', 20, 'FontWeight','bold');
grid on;
legend('show', 'Location', 'southeast'); % Show legend in the bottom-right
%% --- 4. Find and Plot Intersections ---
% NOTE: This section only calculates intersections for the FIRST S-D curve.
% Intersection 1: S-D curve intersects with the SLEW RATE ramp
% G_fit = G_ramp  =>  p(1)*ts + p(2) = slope_ramp * ts
% p(2) = (slope_ramp - p(1)) * ts
ts_intersect1 = p(2) / (slope_ramp - p(1));
G_intersect1 = slope_ramp * ts_intersect1;
% Check if this intersection happens *during* the ramp phase
if ts_intersect1 > 0 && ts_intersect1 <= t_rise
    plot(ts_intersect1, G_intersect1, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8, ...
         'DisplayName', 'Slew-Rate-Limited Operating Point');
    fprintf('Found Slew-Rate-Limited intersection at:\n  t = %.2f ms, G = %.2f mT/m\n', ...
            ts_intersect1, G_intersect1);
end
% Intersection 2: S-D curve intersects with the GRADIENT LIMIT flat-top
% G_fit = G_flat  =>  p(1)*ts + p(2) = grad_lim
% p(1)*ts = grad_lim - p(2)
ts_intersect2 = (grad_lim - p(2)) / p(1);
G_intersect2 = grad_lim; % By definition
% Check if this intersection happens *during* the flat-top phase
if ts_intersect2 > t_rise
    plot(ts_intersect2, G_intersect2, 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 8, ...
         'DisplayName', 'Gradient-Limited Operating Point');
     fprintf('Found Gradient-Limited intersection at:\n  t = %.2f ms, G = %.2f mT/m\n', ...
            ts_intersect2, G_intersect2);
end
%% --- 5. Add Text Annotations ---
% Create the text strings
str_rheo = sprintf('Rheobase = %.2f mT/m', Rheobase_display * tc_display);
str_tc = sprintf('Chronaxie = %.2f ms', tc_display);
str_combined = {str_rheo, str_tc};
% Place the text box in the upper-right corner of the plot
% 'Units', 'normalized' places it relative to the axes (0,0 to 1,1)
text(0.95, 0.95, str_combined, ...
     'Units', 'normalized', ...
     'HorizontalAlignment', 'right', ...
     'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', ...
     'EdgeColor', 'k', ...
     'FontSize', 10);
hold off; % Release the plot