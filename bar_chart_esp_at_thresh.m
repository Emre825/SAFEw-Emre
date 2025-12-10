% Plot Grouped Bar Charts for ESP @ 100% PNS
%
% This script creates two side-by-side bar charts. Each chart displays 6 bars
% representing the shortest ESP (ms) at the 100% PNS threshold for a given scanner.
% The bars are categorized by Model (CONV, SAFE) and Waveform Design (Conventional,
% Asymmetric, Two-slope), with colors distinguishing the design types.
%% --- User Inputs ---
% Data should be 1x6 arrays in the following order:
% 1. Conventional [CONV]
% 2. Asymmetric [CONV]
% 3. 2-slope [CONV]
% 4. Conventional [SAFE]
% 5. Asymmetric [SAFE]
% 6. 2-slope [SAFE]
%
% *** PLEASE REPLACE THIS DUMMY DATA with your exact values ***
% (Placeholder data is from your previous L-curves at 100mT/m for SC72SD and 100mT/m for CimaX)
esp_cimax = [2.66, 2.56, 2.48, 2.56, 2.45, 2.39];
esp_sc72 = [2.78, 2.65, 2.59, 2.64, 2.49, 2.40];
%% --- Data Preparation ---
% Prepare data for plotting. Each element in the cell array will be for one scanner.
% The order of values in each array remains: [ConvCONV, AsymCONV, 2sCONV, ConvSAFE, AsymSAFE, 2sSAFE]
scanner_data{1} = esp_cimax;
scanner_data{2} = esp_sc72;
% X-axis tick labels for each bar
bar_labels = {'Conv [CONV]', 'POPE [CONV]', '2-POPE [CONV]', ...
              'Conv [SAFE]', 'POPE [SAFE]', '2-POPE [SAFE]'};
% Get default MATLAB color order for consistent coloring
default_colors = get(groot, 'defaultAxesColorOrder');
% Assign colors based on waveform design
color_map = [
    default_colors(1, :); % Color 1 for Conventional
    default_colors(2, :); % Color 2 for Asymmetric
    default_colors(3, :); % Color 3 for Two-slope
    default_colors(1, :); % Color 1 for Conventional (again for SAFE model)
    default_colors(2, :); % Color 2 for Asymmetric (again for SAFE model)
    default_colors(3, :); % Color 3 for Two-slope (again for SAFE model)
];
% Scanner titles
scanner_titles = {'A. CimaX', 'B. SC72SD (W60)'};
%% --- Plotting ---
fig = figure('Color', 'w', 'WindowState', 'maximized');

pos1 = [0.08, 0.20, 0.4, 0.7];  % Position for left plot
pos2 = [0.52, 0.20, 0.4, 0.7];  % Position for right plot (0.52 = 0.08(left) + 0.4(width) + 0.04(gap))
positions = {pos1, pos2};

for i = 1:2 % Loop for each scanner
    ax = axes('Position', positions{i});
    hold(ax, 'on');
    current_data = scanner_data{i};
    % Create individual bars to assign specific colors
    h_bars = zeros(1, numel(current_data));
    for j = 1:numel(current_data)
        h_bars(j) = bar(ax, j, current_data(j), 'FaceColor', color_map(j,:), 'BarWidth', 0.8);
    end
    % Set labels and title
    title(ax, scanner_titles{i}, 'FontSize', 16, 'FontWeight', 'bold');
    ylabel(ax, 'ESP @ PNS threshold [ms]', 'FontSize', 14, 'FontWeight', 'bold');
    set(ax, 'XTick', 1:numel(bar_labels), 'XTickLabel', bar_labels, ...
        'XTickLabelRotation', 45, 'FontSize', 14, 'FontWeight', 'bold');
    % Adjust Y-axis limits
    max_val = max(current_data);
    ylim(ax, [0, max_val * 1.1]); % Start from 0, add 10% padding
    grid(ax, 'on');
    % Add text labels on top of each bar
    for j = 1:numel(current_data)
        text(ax, j, current_data(j), sprintf('%.2f', current_data(j)), ...
             'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center', ...
             'FontSize', 9, 'FontWeight', 'bold');
    end
    hold(ax, 'off');
end
% Adjust layout for better spacing
% This often requires manual tweaking for aesthetics
pos = get(fig, 'Position');
set(fig, 'Position', [pos(1) pos(2) 1.2*pos(3) pos(4)]); % Widen figure a bit
