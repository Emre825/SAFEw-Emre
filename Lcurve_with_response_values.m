ESP_ms = [1.38 1.42 1.46 1.52 1.58 1.68 1.82];

PNS_sym  = [100 96 91 86 81 74 66];
PNS_asym = [99 91 86 77 69 64 58];
PNS_two  = [93 87 81 74 68 61 55];

C_sym  = [132 123 116 107 99 88 76];
C_asym = [129 116 107 99 97 86 76];
C_two  = [127 119 107 99 91 86 72];

idxA = find(PNS_asym<=100, 1, 'first');
idxS = find(PNS_sym <=100,  1, 'first');
idxT = find(PNS_two <=100,  1, 'first');

figure('Color','w'); hold on; grid on

ax = gca;
ax.GridColor = [0.3 0.3 0.3];   % gray color
ax.GridAlpha = 0.1;             % transparency (0 = invisible, 1 = solid)
ax.MinorGridColor = [0.3 0.3 0.3];
ax.MinorGridAlpha = 0.15;       % lighter minor grid
grid on

% PNS (solid)
h1 = plot(ESP_ms, PNS_sym,  '-o','LineWidth',1.2,'MarkerSize',4,'DisplayName','Canonical [PNS]');
h2 = plot(ESP_ms, PNS_asym, '-s','LineWidth',1.2,'MarkerSize',4,'DisplayName','Asymmetric [PNS]');
h3 = plot(ESP_ms, PNS_two,  '-d','LineWidth',1.2,'MarkerSize',4,'DisplayName','Two-slope [PNS]');

% Conv (dashed, thicker, same colors)
plot(ESP_ms, C_sym,  '--o','LineWidth',1.2,'MarkerSize',4,'Color',get(h1,'Color'),'DisplayName','Canonical [Conv]');
plot(ESP_ms, C_asym, '--s','LineWidth',1.2,'MarkerSize',4,'Color',get(h2,'Color'),'DisplayName','Asymmetric [Conv]');
plot(ESP_ms, C_two,  '--d','LineWidth',1.2,'MarkerSize',4,'Color',get(h3,'Color'),'DisplayName','Two-slope [Conv]');

xlabel('ESP (ms)', 'FontSize', 30, 'FontWeight', 'bold');
ylabel('Value (%)', 'FontSize', 30, 'FontWeight', 'bold');
title('PNS and Conv. Model Response vs ESP (g_{max}=40 mT/m, flat-top=1 ms)', 'FontSize', 32, 'FontWeight', 'bold');

% Mark first <=100% (do not add to legend)
if ~isempty(idxS), plot(ESP_ms(idxS), PNS_sym(idxS),  'ko','MarkerFaceColor',[0.2 0.2 0.2],'HandleVisibility','off'); end
if ~isempty(idxA), plot(ESP_ms(idxA), PNS_asym(idxA), 'ks','MarkerFaceColor',[0.2 0.2 0.2],'HandleVisibility','off'); end
if ~isempty(idxT), plot(ESP_ms(idxT), PNS_two(idxT),  'kd','MarkerFaceColor',[0.2 0.2 0.2],'HandleVisibility','off'); end

all_vals = [PNS_sym PNS_asym PNS_two C_sym C_asym C_two];
xlim([min(ESP_ms)*0.9, max(ESP_ms)*1.05]);
ylim([0, max(all_vals)*1.05]);
text(min(ESP_ms)*0.94, 3, '\leftarrow lower is better', 'FontSize', 12);

leg = legend('Location', 'northeast', 'FontSize', 14, 'FontWeight', 'bold');
set(leg, 'Units','normalized');
set(leg,'position',[0.65 0.70 0.30 0.35]);
set(gca, 'FontSize', 12, 'FontWeight', 'bold', 'LineWidth', 1.2);
