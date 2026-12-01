% Isteresi_dielettrica.m
% Polarization losses in a dielectric: phase shift between E and D in time
% and corresponding hysteresis loops in the E-D plane (Chapter 3).
%
% Produces, with the names expected by Chapter 3:
%   ED_theta0.png / .eps        (theta = 0)
%   ED_theta0p3142.png / .eps   (theta = pi/10 = 18 deg)
%   ED_theta0p6283.png / .eps   (theta = pi/5  = 36 deg)
%   ED_isteresi.png / .eps      (the three loops superimposed)
%
% Requires: fig_style.m, save_fig.m

clear
close all

% ---------- LaTeX interpreter everywhere (labels, titles, legends, ticks) ----------
fig_style;   % graphic conventions of the notes (see fig_style.m)


f     = 2e6;                  % frequency
w     = 2*pi*f;
nper  = 2;                    % periods shown (2 makes the phase shift readable)
time  = linspace(0, nper/f, 2000);
theta = [0, pi/10, pi/5];     % phase shift between D and E
names = {'ED_theta0', 'ED_theta0p3142', 'ED_theta0p6283'};
lbl   = {'$\theta = 0$', '$\theta = \pi/10 = 18^\circ$', '$\theta = \pi/5 = 36^\circ$'};
sty   = {'-', '--', '-.'};    % distinct styles: the figures stay readable in black and white

% ---------------------------------------------------------------- time waveforms
for k = 1:numel(theta)
    E = sin(w*time);
    D = sin(w*time - theta(k));

    figure('Color','w')
    plot(time*1e6, E, 'b-',  'LineWidth',1.6); hold on
    plot(time*1e6, D, 'r-.', 'LineWidth',1.6);
    xlabel('$\mathrm{Time\ [\mu s]}$','Interpreter','latex')
    ylabel('$E/E_M,\ D/D_M$','Interpreter','latex')
    title(lbl{k},'Interpreter','latex')
    legend({'$E(t)/E_M$','$D(t)/D_M$'}, 'Interpreter','latex', ...
           'Location','northoutside','Orientation','horizontal', ...
           'AutoUpdate','off')
    ylim([-1.25 1.25]); xlim([0 nper/f*1e6]); grid on
    
    % dimension line for the time delay between the two peaks: Dt = theta/w
    if theta(k) > 0
        tE = (pi/2)/w;                       % first peak of E
        tD = (pi/2 + theta(k))/w;            % first peak of D
        yq = 1.12;
        plot([tE tD]*1e6, [yq yq], 'k-', 'LineWidth',1.0, 'HandleVisibility','off')
        plot(tE*1e6, yq, 'k<', 'MarkerFaceColor','k','MarkerSize',4, 'HandleVisibility','off')
        plot(tD*1e6, yq, 'k>', 'MarkerFaceColor','k','MarkerSize',4, 'HandleVisibility','off')
        text(mean([tE tD])*1e6, yq+0.09, '$\theta/\omega$', ...
             'Interpreter','latex','HorizontalAlignment','center')
    end

    save_fig(names{k}, 8, 6);
end

% ---------------------------------------------------------------- loops in the E-D plane
phi = linspace(0, 2*pi, 2000);
figure('Color','w'); hold on
for k = 1:numel(theta)
    E = sin(phi);
    D = sin(phi - theta(k));
    plot(E, D, sty{k}, 'LineWidth',1.6)
end
xlabel('$E/E_M$','Interpreter','latex')
ylabel('$D/D_M$','Interpreter','latex')
legend(lbl, 'Interpreter','latex','Location','east','AutoUpdate','off')
text(-1.10, 1.02, '$\mathrm{loop\ area} = \pi E_M D_M \sin\theta$', ...
     'Interpreter','latex')
text(-1.10, 0.87, '$\theta = 0 \Rightarrow$ no losses', ...
     'Interpreter','latex')
axis equal; xlim([-1.15 1.80]); ylim([-1.15 1.15]); grid on
save_fig('ED_isteresi', 8, 6);
