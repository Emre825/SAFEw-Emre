% --- plot: Gx (left) and R_x (right) ---
figure('Color','w'); hold on;

yyaxis left
plot(t_ms, Gx, 'k','LineWidth',1.8,'DisplayName','G_x');
yline( gmax,  '--k','g_{max}','HandleVisibility','off');
yline(-gmax,  '--k','-g_{max}','HandleVisibility','off');
ylabel('G_x (T/m)');

yyaxis right
ax = gca; ax.LineStyleOrder = {'-'};            
plot(tS_ms, Rx, 'm','LineWidth',1.8,'DisplayName','R_x(t)');
ylabel('Convolutional response (a.u.)');
ymax = 2.2; ymin = -2.2;
ylim([ymin, ymax]);
[rxmax, kmax] = max(Rx);
plot(tS_ms(kmax), rxmax, 'ro','MarkerFaceColor','r','HandleVisibility','off');

xlabel('Time (ms)');
title(sprintf('G_x and Convolutional Model Response R_x(t) (Max: %.3f)', rxmax));
legend('Location','best');
