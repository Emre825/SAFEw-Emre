% MATLAB Script: Plot 2x2 Grid
%
% The top-left, top-right, and bottom-left subplots contain L-curves.
% The bottom-right subplot contains ESP vs Grad. Moment graph.
%% --- User Inputs (4 Sets) ---

% --- Plot 1 Inputs (Top-Left) --- 
ESP_ms_all{1} = [1.54 1.62 1.7 1.82 1.98 2.22 2.62];
PNS_sym_all{1}  = [102 94 87 78 69 58 47];
PNS_asym_all{1} = [99 88 77 70 63 54 44];
PNS_two_all{1}  = [94 84 75 68 60 52 42];
C_sym_all{1}  = [122 110 100 88 76 63 49];
C_asym_all{1} = [117 100 90 81 71 59 46];
C_two_all{1}  = [113 97 87 77 67 57 45];
title_all{1} = 'G_{nom}=48 mT/m';

% --- Plot 2 Inputs (Top-Right) ---
ESP_ms_all{2} = [2.12 2.26 2.44 2.68 3.02 3.52];
PNS_sym_all{2}  = [130 119 107 94 80 66];
PNS_asym_all{2} = [123 110 100 89 77 65];
PNS_two_all{2}  = [120 107 96 85 75 63];
C_sym_all{2}  = [141 127 113 99 84 68];
C_asym_all{2} = [132 119 106 93 80 65];
C_two_all{2}  = [130 115 104 91 78 64];
title_all{2} = 'G=100 mT/m';

% --- Plot 3 Inputs (Bottom-Left) ---
ESP_ms_all{3} = [3.23 3.37 3.51 3.67 3.87 4.09 4.35];
PNS_sym_all{3}  = [147 140 133 125 117 110 102];
PNS_asym_all{3} = [143 137 130 123 116 109 101];
PNS_two_all{3}  = [139 132 125 119 112 106 99];
C_sym_all{3}  = [152 144 136 129 120 112 104];
C_asym_all{3} = [145 139 131 124 116 109 101];
C_two_all{3}  = [143 135 129 121 114 108 99];
title_all{3} = 'G_{max}=200 mT/m';

% --- Plot 4 Inputs (Bottom-Right) ---
grad_moment_p4 = [48 100 200];
ESP_sym_p4  = [1.56 2.56 4.41];
ESP_asym_p4 = [1.54 2.45 4.38];
ESP_two_p4  = [1.53 2.39 4.33];
ESP_sym_conv_p4 = [1.7 2.66 4.51];
ESP_asym_conv_p4 = [1.61 2.56 4.4];
ESP_two_conv_p4 = [1.6 2.48 4.31];
title_p4 = 'ESP vs Gradient Moment';

%% --- Main Figure Setup ---
figure('Color','w', 'WindowState', 'maximized');
tl = tiledlayout(2, 2);
tl.TileSpacing = 'compact';
tl.Padding = 'compact';
ax_handles = gobjects(1, 4);

%% --- Plotting Loop (Plots 1, 2, 3) ---
for i = 1:3
    % --- Get Data for this subplot ---
    ESP_ms = ESP_ms_all{i};
    PNS_sym = PNS_sym_all{i};
    PNS_asym = PNS_asym_all{i};
    PNS_two = PNS_two_all{i};
    C_sym = C_sym_all{i};
    C_asym = C_asym_all{i};
    C_two = C_two_all{i};
    plot_title = title_all{i};

    % --- Calculations for this subplot ---
    idxA = find(PNS_asym<=100, 1, 'first');
    idxS = find(PNS_sym <=100,  1, 'first');
    idxT = find(PNS_two <=100,  1, 'first');

    % --- Select the tile and plot ---
    ax = nexttile(i);
    ax_handles(i) = ax;
    hold(ax, 'on');
    
    % --- Apply Grid Style ---
    ax.GridColor = [0.3 0.3 0.3];
    ax.GridAlpha = 0.1;
    ax.MinorGridColor = [0.3 0.3 0.3];
    ax.MinorGridAlpha = 0.15;
    grid(ax, 'on');

    % --- Plot Data ---
    % PNS (solid)
    h1 = plot(ax, ESP_ms, PNS_sym,  '-o','LineWidth',1.2,'MarkerSize',4,'DisplayName','Conventional [SAFE]');
    h2 = plot(ax, ESP_ms, PNS_asym, '-s','LineWidth',1.2,'MarkerSize',4,'DisplayName','POPE [SAFE]');
    h3 = plot(ax, ESP_ms, PNS_two,  '-d','LineWidth',1.2,'MarkerSize',4,'DisplayName','2-POPE [SAFE]');
    % Conv (dashed, thicker, same colors)
    plot(ax, ESP_ms, C_sym,  '--o','LineWidth',1.2,'MarkerSize',4,'Color',get(h1,'Color'),'DisplayName','Conventional [CONV]');
    plot(ax, ESP_ms, C_asym, '--s','LineWidth',1.2,'MarkerSize',4,'Color',get(h2,'Color'),'DisplayName','POPE [CONV]');
    plot(ax, ESP_ms, C_two,  '--d','LineWidth',1.2,'MarkerSize',4,'Color',get(h3,'Color'),'DisplayName','2-POPE [CONV]');
    
    % --- Labels and Title (Font sizes adjusted for subplots) ---
    xlabel(ax, 'ESP [ms]', 'FontSize', 22, 'FontWeight', 'bold');
    ylabel(ax, 'PNS metric (%100 indicates stim.)', 'FontSize', 22, 'FontWeight', 'bold');
    % title(ax, plot_title, 'FontSize', 24, 'FontWeight', 'bold');

    % --- NEW: Add gmax text box ---
    text(ax, 0.05, 0.95, plot_title, ...
         'Units', 'normalized', ...
         'HorizontalAlignment', 'left', ...
         'VerticalAlignment', 'top', ...
         'BackgroundColor', 'w', ...
         'EdgeColor', 'k', ...
         'FontSize', 12, ...
         'FontWeight', 'bold');

    % --- Mark first <=100% ---
    if ~isempty(idxS), plot(ax, ESP_ms(idxS), PNS_sym(idxS),  'ko','MarkerFaceColor',[0.2 0.2 0.2],'HandleVisibility','off'); end
    if ~isempty(idxA), plot(ax, ESP_ms(idxA), PNS_asym(idxA), 'ks','MarkerFaceColor',[0.2 0.2 0.2],'HandleVisibility','off'); end
    if ~isempty(idxT), plot(ax, ESP_ms(idxT), PNS_two(idxT),  'kd','MarkerFaceColor',[0.2 0.2 0.2],'HandleVisibility','off'); end
    
    % --- Axis Limits and Text ---
    all_vals = [PNS_sym PNS_asym PNS_two C_sym C_asym C_two];
    xlim(ax, [min(ESP_ms)*0.9, max(ESP_ms)*1.05]);
    ylim(ax, [0, max(all_vals)*1.05]);
    
    % --- Legend ---
    leg = legend(ax, 'Location', 'northeast', 'FontSize', 13, 'FontWeight', 'bold');
    % Note: Custom legend positioning with 'set(leg,'position',...)'
    % is not recommended with tiledlayout as it can break alignment.
    
    % --- Final Axis Properties ---
    set(ax, 'FontSize', 15, 'FontWeight', 'bold', 'LineWidth', 1.2);
    hold(ax, 'off');
end

%% --- Plot 4 (Bottom-Right): ESP vs. Gradient Moment ---

% --- Select the tile and plot ---
ax = nexttile(4);
ax_handles(4) = ax;
hold(ax, 'on');

% --- Apply Grid Style ---
ax.GridColor = [0.3 0.3 0.3];
ax.GridAlpha = 0.1;
ax.MinorGridColor = [0.3 0.3 0.3];
ax.MinorGridAlpha = 0.15;
grid(ax, 'on');

% --- Plot Data ---
% ESP PNS (Solid)
h1 = plot(ax, grad_moment_p4, ESP_sym_p4,  '-o','LineWidth',1.2,'MarkerSize',4,'DisplayName','Conventional [SAFE]');
h2 = plot(ax, grad_moment_p4, ESP_asym_p4, '-s','LineWidth',1.2,'MarkerSize',4,'DisplayName','Asymmetric [SAFE]');
h3 = plot(ax, grad_moment_p4, ESP_two_p4,  '-d','LineWidth',1.2,'MarkerSize',4,'DisplayName','2-slope [SAFE]');
% ESP Conv (dashed, thicker, same colors)
plot(ax, grad_moment_p4, ESP_sym_conv_p4,  '--o','LineWidth',1.2,'MarkerSize',4,'Color',get(h1,'Color'),'DisplayName','Conventional [CONV]');
plot(ax, grad_moment_p4, ESP_asym_conv_p4, '--s','LineWidth',1.2,'MarkerSize',4,'Color',get(h2,'Color'),'DisplayName','Asymmetric [CONV]');
plot(ax, grad_moment_p4, ESP_two_conv_p4,  '--d','LineWidth',1.2,'MarkerSize',4,'Color',get(h3,'Color'),'DisplayName','2-slope [CONV]');

% === X-axis only shows grad_moment values ===
xticks(ax, grad_moment_p4);
xticklabels(ax, string(grad_moment_p4));

% === Display ESP values next to markers ===
offset = 0.12;  % vertical offset so text doesn't overlap with markers
for i = 1:numel(grad_moment_p4)
    text(ax, grad_moment_p4(i), ESP_two_p4(i) - offset, sprintf('%.2f', ESP_two_p4(i)), ...
        'Color', get(h3,'Color'), 'FontSize', 10, 'Fontweight', 'bold', 'HorizontalAlignment','center');
    text(ax, grad_moment_p4(i), ESP_sym_conv_p4(i) + offset, sprintf('%.2f', ESP_sym_conv_p4(i)), ...
        'Color', get(h1,'Color'), 'FontSize', 10, 'Fontweight', 'bold', 'HorizontalAlignment','center');
end

% --- Labels and Title (Font sizes adjusted for subplots) ---
xlabel(ax, 'Gradient moment under flat top [mT*ms/m]', 'FontSize', 22, 'FontWeight', 'bold');
ylabel(ax, 'ESP @ PNS threshold [ms]', 'FontSize', 22, 'FontWeight', 'bold');
% title(ax, title_p4, 'FontSize', 24, 'FontWeight', 'bold');

% --- Axis Limits ---
all_vals_p4 = [ESP_sym_p4 ESP_asym_p4 ESP_two_p4 ESP_sym_conv_p4 ESP_asym_conv_p4 ESP_two_conv_p4];
xlim(ax, [min(grad_moment_p4)*0.9, max(grad_moment_p4)*1.05]);
ylim(ax, [0, max(all_vals_p4)*1.05]);

% --- Legend (Adjusted for tiledlayout) ---
leg = legend(ax, 'Location', 'northeast', 'FontSize', 13, 'FontWeight', 'bold');

% --- Final Axis Properties ---
set(ax, 'FontSize', 15, 'FontWeight', 'bold', 'LineWidth', 1.2);
hold(ax, 'off');

%% --- Add Main Title ---
%title(tl, 'SC72 (W60)', 'FontSize', 25, 'FontWeight', 'bold');
