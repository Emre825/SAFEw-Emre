grad_moment = [40 70 100 135];

ESP_sym  = [1.38 2.02 2.64 3.34];
ESP_asym = [1.37 1.83 2.49 3.24];
ESP_two  = [1.37 1.80 2.40 3.15];
ESP_sym_conv = [1.58 2.16 2.78 3.46];
ESP_asym_conv = [1.47 2.04 2.65 3.34];
ESP_two_conv = [1.46 1.98 2.59 3.27];

figure('Color','w'); hold on; grid on

ax = gca;
ax.GridColor = [0.3 0.3 0.3];   % gray color
ax.GridAlpha = 0.1;             % transparency (0 = invisible, 1 = solid)
ax.MinorGridColor = [0.3 0.3 0.3];
ax.MinorGridAlpha = 0.15;       % lighter minor grid
grid on

% ESP PNS (Solid)
h1 = plot(grad_moment, ESP_sym,  '-o','LineWidth',1.2,'MarkerSize',4,'DisplayName','Canonical [PNS]');
h2 = plot(grad_moment, ESP_asym, '-s','LineWidth',1.2,'MarkerSize',4,'DisplayName','Asymmetric [PNS]');
h3 = plot(grad_moment, ESP_two,  '-d','LineWidth',1.2,'MarkerSize',4,'DisplayName','Two-slope [PNS]');

% ESP Conv (dashed, thicker, same colors)
plot(grad_moment, ESP_sym_conv,  '--o','LineWidth',1.2,'MarkerSize',4,'Color',get(h1,'Color'),'DisplayName','Canonical [Conv]');
plot(grad_moment, ESP_asym_conv, '--s','LineWidth',1.2,'MarkerSize',4,'Color',get(h2,'Color'),'DisplayName','Asymmetric [Conv]');
plot(grad_moment, ESP_two_conv,  '--d','LineWidth',1.2,'MarkerSize',4,'Color',get(h3,'Color'),'DisplayName','Two-slope [Conv]');

% === X-axis only shows grad_moment values ===
xticks(grad_moment);
xticklabels(string(grad_moment));

% === Display ESP values next to markers ===
offset = 0.07;  % vertical offset so text doesn't overlap with markers
for i = 1:numel(grad_moment)
    text(grad_moment(i), ESP_two(i) - offset, sprintf('%.2f', ESP_two(i)), ...
        'Color', get(h3,'Color'), 'FontSize', 9, 'Fontweight', 'bold', 'HorizontalAlignment','center');
    text(grad_moment(i), ESP_sym_conv(i) + offset, sprintf('%.2f', ESP_sym_conv(i)), ...
        'Color', get(h1,'Color'), 'FontSize', 9, 'Fontweight', 'bold', 'HorizontalAlignment','center');
end

xlabel('Gradient Moment (mT*ms/m)', 'FontSize', 25, 'FontWeight', 'bold');
ylabel('ESP (ms)', 'FontSize', 30, 'FontWeight', 'bold');
title('ESP vs Gradient Moment (flat-top=1 ms)', 'FontSize', 30, 'FontWeight', 'bold');

all_vals = [ESP_sym ESP_asym ESP_two ESP_sym_conv ESP_asym_conv ESP_two_conv];
xlim([min(grad_moment)*0.9, max(grad_moment)*1.05]);
ylim([0, max(all_vals)*1.05]);

leg = legend('Location', 'northeast', 'FontSize', 14, 'FontWeight', 'bold');
set(leg, 'Units','normalized');
set(leg,'position',[0.65 0.70 0.30 0.35]);
set(gca, 'FontSize', 15, 'FontWeight', 'bold', 'LineWidth', 1.2);
