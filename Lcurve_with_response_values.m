ESP_ms = [1.42 1.52 1.68 2.02 2.68 3.52];

PNS_sym  = [140 120 97 70 47 34];
PNS_asym = [134 108 88 65 43 31];
PNS_two  = [124 104 85 62 42 30];
PNS_ref  = [124 101 83 62 41 30];

C_sym  = [153 132 109 80 52 37];
C_asym = [147 120 100 74 50 37];
C_two  = [138 117 97 72 48 37];
C_ref  = [138 114 95 71 48 35];

idxA = find(PNS_asym<=100, 1, 'first');
idxS = find(PNS_sym <=100,  1, 'first');
idxT = find(PNS_two <=100,  1, 'first');
idxR = find(PNS_ref <=100,  1, 'first');

figure('Color','w'); hold on; grid on

% PNS (solid)
h1 = plot(ESP_ms, PNS_sym,  '-o','LineWidth',1.2,'MarkerSize',4,'DisplayName','Canonical [PNS]');
h2 = plot(ESP_ms, PNS_asym, '-s','LineWidth',1.2,'MarkerSize',4,'DisplayName','Asymmetric [PNS]');
h3 = plot(ESP_ms, PNS_two,  '-d','LineWidth',1.2,'MarkerSize',4,'DisplayName','Two-slope grid [PNS]');
h4 = plot(ESP_ms, PNS_ref,  '-^','LineWidth',1.2,'MarkerSize',4,'DisplayName','Two-slope + fminsearch [PNS]');

% Conv (dashed, thicker, same colors)
plot(ESP_ms, C_sym,  '--o','LineWidth',1.2,'MarkerSize',4,'Color',get(h1,'Color'),'DisplayName','Canonical [Conv]');
plot(ESP_ms, C_asym, '--s','LineWidth',1.2,'MarkerSize',4,'Color',get(h2,'Color'),'DisplayName','Asymmetric [Conv]');
plot(ESP_ms, C_two,  '--d','LineWidth',1.2,'MarkerSize',4,'Color',get(h3,'Color'),'DisplayName','Two-slope grid [Conv]');
plot(ESP_ms, C_ref,  '--^','LineWidth',1.2,'MarkerSize',4,'Color',get(h4,'Color'),'DisplayName','Two-slope + fminsearch [Conv]');

xlabel('ESP (ms)');
ylabel('Value (PNS %, Conv a.u.)');
title('PNS and convolutional response vs ESP (g_{max}=50 mT/m, flat-top=1 ms)');

% Mark first <=100% (do not add to legend)
if ~isempty(idxS), plot(ESP_ms(idxS), PNS_sym(idxS),  'ko','MarkerFaceColor',[0.2 0.2 0.2],'HandleVisibility','off'); end
if ~isempty(idxA), plot(ESP_ms(idxA), PNS_asym(idxA), 'ks','MarkerFaceColor',[0.2 0.2 0.2],'HandleVisibility','off'); end
if ~isempty(idxT), plot(ESP_ms(idxT), PNS_two(idxT),  'kd','MarkerFaceColor',[0.2 0.2 0.2],'HandleVisibility','off'); end
if ~isempty(idxR), plot(ESP_ms(idxR), PNS_ref(idxR),  'k^','MarkerFaceColor',[0.2 0.2 0.2],'HandleVisibility','off'); end

all_vals = [PNS_sym PNS_asym PNS_two PNS_ref C_sym C_asym C_two C_ref];
xlim([min(ESP_ms)*0.9, max(ESP_ms)*1.05]);
ylim([0, max(all_vals)*1.05]);
text(min(ESP_ms)*0.94, 3, '\leftarrow lower is better');

legend('Location','northeast');
