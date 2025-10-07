ESP_ms = [2.62 2.74 2.92 3.02 3.12 3.24 3.36 3.52 3.86 4.34];

PNS_sym  = [192 181 168 161 155 149 143 136 124 110];   % single slew (canonical)
PNS_asym = [178 166 154 149 142 137 131 125 112 100];   % different up/down slews
PNS_two  = [172 161 149 143 137 132 126 120 108 96];   % joint-grid two-slope
PNS_ref  = [170 159 147 142 136 131 125 119 107 96];   % fminsearch-refined

idxA = find(PNS_asym<=100, 1, 'first');
idxS = find(PNS_sym <=100,  1, 'first');
idxT = find(PNS_two <=100,  1, 'first');
idxR = find(PNS_ref <=100,  1, 'first');

figure('Color','w'); hold on; grid on
plot(ESP_ms, PNS_sym,  '-o','LineWidth',1.6,'MarkerSize',6,'DisplayName','Canonical (single slew)');
plot(ESP_ms, PNS_asym, '-s','LineWidth',1.6,'MarkerSize',6,'DisplayName','Asymmetric (up/down)');
plot(ESP_ms, PNS_two,  '-d','LineWidth',1.6,'MarkerSize',6,'DisplayName','Two-slope (joint grid)');
plot(ESP_ms, PNS_ref,  '-^','LineWidth',1.8,'MarkerSize',6,'DisplayName','Two-slope + fminsearch');

xlabel('ESP (ms)'); ylabel('PNS (%)');
title('L-curve at g_{max}=200 mT/m, flat-top=1 ms');
legend('Location','northeast');

% Mark first <=100% points if present
if ~isempty(idxS)
    plot(ESP_ms(idxS), PNS_sym(idxS),  'ko','MarkerFaceColor',[0.2 0.2 0.2], 'DisplayName','Canonical ≤100%');
end
if ~isempty(idxA)
    plot(ESP_ms(idxA), PNS_asym(idxA), 'ks','MarkerFaceColor',[0.2 0.2 0.2], 'DisplayName','Asymmetric ≤100%');
end
if ~isempty(idxT)
    plot(ESP_ms(idxT), PNS_two(idxT),  'kd','MarkerFaceColor',[0.2 0.2 0.2], 'DisplayName','Two-slope ≤100%');
end
if ~isempty(idxR)
    plot(ESP_ms(idxR), PNS_ref(idxR),  'k^','MarkerFaceColor',[0.2 0.2 0.2], 'DisplayName','fminsearch ≤100%');
end

% Axes and "better" cue
xlim([min(ESP_ms)*0.9, max(ESP_ms)*1.05]);
ylim([0, max([PNS_asym PNS_sym PNS_two PNS_ref])*1.05]);
text(min(ESP_ms)*0.94, 3, '\leftarrow better (toward origin)');