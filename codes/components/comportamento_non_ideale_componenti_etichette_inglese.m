% comportamento_non_ideale_componenti_etichette_inglese.m
%
% Non-ideal behaviour of resistors, capacitors and inductors (Chapter 3).
% Produces the Bode plots of the impedance of the three components with
% their parasitics (Magnitude_*.png, Phase_*.png), the Monte Carlo analysis
% of the resistor with a 10% tolerance on C_p (MC_Resistor_*.png) and the
% comparison between Monte Carlo and polynomial chaos expansion
% (PCE_vs_MC_*.png).
%
% Requires: fig_style.m, save_fig.m, plot_pdf_cdf.m, do_pdfcdf_compare.m,
%           freq_label.m, hermite_basis_norm.m

clear
close all

% ---------- LaTeX interpreter everywhere (labels, titles, legends, ticks) ----------
fig_style;   % graphic conventions of the notes (see fig_style.m)

% Constants
mu0 = 4*pi*1e-7; eps0 = 8.8541878e-12;

% Resistor
R = 1e5; Cp_R = 1.12e-12;

% Capacitor
C = 470e-12; Rs_C = 0.8e-3;

% Inductor
% R_w is the winding resistance, IN SERIES with L (called R_w in Chapter 3).
% NOTE: with R_w = 1 mOhm the quality factor at resonance is huge and the peak
% of |Z_L| is L/(R_w*C_p) ~ 7e8 Ohm: the value seen in the plot depends only
% on where the closest point of the frequency grid falls.
% A realistic value (tenths of an ohm or more) makes the peak physical and stable.
L = 1.2e-6; Rw_L = 1e-3; Cp_L = 1.7e-12;
% L = 1.2e-6; Rw_L = 0.5;  Cp_L = 1.7e-12;   % more realistic alternative

% Leads
l=1e-2; r0=0.24e-3; d=8e-3;

% Frequency
fmin=100;
fmax=10e9;
nf=10001;
freq = logspace(log10(fmin),log10(fmax),nf);
omega = 2*pi*freq;

% Lt and Ct of the leads
Lt = mu0*l/pi*log(d/r0);
Ct = pi*eps0*l/log(d/r0);

% Resistor
Z_R_ideale = R*ones(1,nf);
Ceq_R = Cp_R+Ct;
Z_R = 1i*omega*Lt+R./(1+1i*omega*R*Ceq_R);
f1_R = 1/(2*pi*R*Ceq_R);
f2_R = 1/(2*pi*sqrt(Lt*Ceq_R));

Z_R_asint=zeros(1,nf);

for k=1:length(freq)
    if freq(k)<f1_R
        Z_R_asint(k)=R;
    elseif freq(k)>f1_R&&freq(k)<f2_R
        Z_R_asint(k)=1/(1j*omega(k)*Ceq_R);
    else
        Z_R_asint(k)=1j*omega(k)*Lt;
    end
end
figure
loglog(freq,abs(Z_R_ideale),freq,abs(Z_R),'r--',freq,abs(Z_R_asint),'m-.','linewidth',1.5)
xlabel('$\mathrm{Frequency\ [Hz]}$','Interpreter','latex')
ylabel('$|Z_R|\ [\Omega]$','Interpreter','latex');
legend('$\mathrm{Ideal\ resistor}$','$\mathrm{Real\ resistor}$','$\mathrm{Asymptotic\ resistor}$','Location', 'best','Interpreter','latex')
xline(f2_R,'k:','HandleVisibility','off');
% The label goes above the axes box: inside it would be clipped by the
% border, or fall on the curve, depending on the component. Text objects are
% not clipped, so they can be placed outside the axes.
yl = ylim;  text(f2_R, yl(2)*1.7, 'SRF', 'HorizontalAlignment','center', ...
                 'VerticalAlignment','bottom', 'Interpreter','latex');

grid
save_fig('Magnitude_Resistor');

figure
semilogx(freq,angle(Z_R_ideale)*180/pi,freq,angle(Z_R)*180/pi,'r--',freq,angle(Z_R_asint)*180/pi,'m-.','linewidth',1.5)
xlabel('$\mathrm{Frequency\ [Hz]}$','Interpreter','latex')
ylabel('$\angle Z_R\ [\mathrm{deg}]$','Interpreter','latex');
ylim([-100 100]); yticks(-90:45:90);
legend('$\mathrm{Ideal\ resistor}$','$\mathrm{Real\ resistor}$','$\mathrm{Asymptotic\ resistor}$','Location', 'best','Interpreter','latex')

grid
save_fig('Phase_Resistor');


% Capacitor
Z_C_ideale = 1./(1i*omega*C);
Z_C = Rs_C+1i*omega*Lt+1./(1i*omega*C);
f1_C = 1/(2*pi*sqrt(Lt*C));

Z_C_asint = zeros(1,nf);
for k=1:length(freq)
    if freq(k)<f1_C
        Z_C_asint(k)=1/(1j*omega(k)*C);
    else
        Z_C_asint(k)=1j*omega(k)*Lt;
    end
end


figure
loglog(freq,abs(Z_C_ideale),freq,abs(Z_C),'r--',freq,abs(Z_C_asint),'m-.','linewidth',1.5)
xlabel('$\mathrm{Frequency\ [Hz]}$','Interpreter','latex')
ylabel('$|Z_C|\ [\Omega]$','Interpreter','latex');
legend('$\mathrm{Ideal\ capacitor}$','$\mathrm{Real\ capacitor}$','$\mathrm{Asymptotic\ capacitor}$','Location', 'best','Interpreter','latex')
xline(f1_C,'k:','HandleVisibility','off');
yl = ylim;  text(f1_C, yl(2)*1.7, 'SRF', 'HorizontalAlignment','center', ...
                 'VerticalAlignment','bottom', 'Interpreter','latex');

grid
save_fig('Magnitude_Capacitor');

figure
semilogx(freq,angle(Z_C_ideale)*180/pi,freq,angle(Z_C)*180/pi,'r--',freq,angle(Z_C_asint)*180/pi,'m-.','linewidth',1.5)
xlabel('$\mathrm{Frequency\ [Hz]}$','Interpreter','latex')
ylabel('$\angle Z_C\ [\mathrm{deg}]$','Interpreter','latex');
ylim([-100 100]); yticks(-90:45:90);
legend('$\mathrm{Ideal\ capacitor}$','$\mathrm{Real\ capacitor}$','$\mathrm{Asymptotic\ capacitor}$','Location', 'best','Interpreter','latex')

grid
save_fig('Phase_Capacitor');

% Inductor
Z_L_ideale = 1j*omega*L;
% Z_L = R_w (1 + j w L/R_w) / (1 - w^2 L C_p + j w R_w C_p)
Z_L = Rw_L*(1+1j*omega*L/Rw_L)./(1-((omega.^2)*L*Cp_L)+1j*omega*Cp_L*Rw_L);
f1_L = Rw_L/(2*pi*L);
f2_L = 1/(2*pi*sqrt(L*Cp_L));

Z_L_asint=zeros(1,nf);

for k=1:nf
    if freq(k)<f1_L
        Z_L_asint(k)=Rw_L;
    elseif freq(k)>f1_L&&freq(k)<f2_L
        Z_L_asint(k)=1j*omega(k)*L;
    else
        Z_L_asint(k)=1/(1j*omega(k)*Cp_L);
    end
end

figure
loglog(freq,abs(Z_L_ideale),freq,abs(Z_L),'r--',freq,abs(Z_L_asint),'m-.','linewidth',1.5)
xlabel('$\mathrm{Frequency\ [Hz]}$','Interpreter','latex')
ylabel('$|Z_L|\ [\Omega]$','Interpreter','latex');
legend('$\mathrm{Ideal\ inductor}$','$\mathrm{Real\ inductor}$','$\mathrm{Asymptotic\ inductor}$','Location', 'best','Interpreter','latex')
xline(f2_L,'k:','HandleVisibility','off');
yl = ylim;  text(f2_L, yl(2)*1.7, 'SRF', 'HorizontalAlignment','center', ...
                 'VerticalAlignment','bottom', 'Interpreter','latex');

grid
save_fig('Magnitude_Inductor');

figure
semilogx(freq,angle(Z_L_ideale)*180/pi,freq,angle(Z_L)*180/pi,'r--',freq,angle(Z_L_asint)*180/pi,'m-.','linewidth',1.5)
xlabel('$\mathrm{Frequency\ [Hz]}$','Interpreter','latex')
ylabel('$\angle Z_L\ [\mathrm{deg}]$','Interpreter','latex');
ylim([-100 100]); yticks(-90:45:90);
legend('$\mathrm{Ideal\ inductor}$','$\mathrm{Real\ inductor}$','$\mathrm{Asymptotic\ inductor}$','Location', 'best','Interpreter','latex')

grid
save_fig('Phase_Inductor');


%% ===================== MONTE CARLO on Cp_R (resistor) =====================
% Effect of the variability of Cp_R on |Z_R(f)|
% - Distribution: Gaussian N(mu=Cp_R, sigma = alpha*Cp_R)
% - Output: mean and std of |Z_R(f)|, PDF and CDF at 3 representative frequencies

% Monte Carlo parameters
Nmc        = 3000;            % number of samples (increase for more stability)
alpha_sigma = 0.10;           % relative sigma (10% of the mean)
Cp_mu      = Cp_R;
Cp_sigma   = alpha_sigma * Cp_mu;

% Accumulators for running mean and variance (Welford) of |Z_R(f)|
mean_absZR = zeros(1, nf);
M2_absZR   = zeros(1, nf);
k_count    = 0;

% For PDF/CDF: three representative frequencies with respect to f1_R and f2_R
f_low  = max(fmin, f1_R/10);
f_mid  = min(max(fmin, sqrt(f1_R*f2_R)), fmax);
f_high = min(fmax, 10*f2_R);

% Closest indices in the frequency grid
[~, i_low]  = min(abs(freq - f_low));
[~, i_mid]  = min(abs(freq - f_mid));
[~, i_high] = min(abs(freq - f_high));

% Vectors collecting the scalar values of |Z_R| at the three frequencies
ZR_low  = zeros(Nmc,1);
ZR_mid  = zeros(Nmc,1);
ZR_high = zeros(Nmc,1);

% Monte Carlo loop (with a safeguard for Cp > 0)
for i = 1:Nmc
    % sample Cp (prevent non-physical values)
    Cp_i = Cp_mu + Cp_sigma*randn();
    if Cp_i <= 0
        Cp_i = eps;  % force a small positive value if a negative draw occurs
    end
    Ceq_i = Cp_i + Ct;

    % Impedance of the real resistor with this Ceq_i
    % Z_R_i(f) = j*omega*Lt + R./(1 + j*omega*R*Ceq_i)
    Z_R_i = 1i*omega.*Lt + R ./ (1 + 1i*omega*R*Ceq_i);
    a_i   = abs(Z_R_i);

    % Update mean and variance (Welford) of |Z_R(f)|
    k_count   = k_count + 1;
    delta     = a_i - mean_absZR;
    mean_absZR = mean_absZR + delta / k_count;
    delta2    = a_i - mean_absZR;
    M2_absZR  = M2_absZR + delta .* delta2;

    % Store the pointwise values for PDF/CDF
    ZR_low(i)  = a_i(i_low);
    ZR_mid(i)  = a_i(i_mid);
    ZR_high(i) = a_i(i_high);
end

% Standard deviation
std_absZR = sqrt(M2_absZR / max(k_count - 1, 1));

% ---- Plot: mean +- 1 sigma vs frequency, compared with the nominal case ----
figure
hold on
x = freq(:);
m = mean_absZR(:);
s = std_absZR(:);
% +-1 sigma band. On a logarithmic axis non-positive values cannot be drawn:
% the floor is one decade below the minimum of the mean, not eps, which
% would squeeze the axis over twenty decades.
y_floor = min(m(m>0))/10;
fill([x(:); flipud(x(:))], [max(m-s,y_floor); flipud(m+s)], [0.9 0.9 0.9], ...
    'EdgeColor', 'none', 'HandleVisibility','off'); % light grey
plot(freq, abs(Z_R), 'r--', 'LineWidth', 1.5)                  % nominal case
plot(freq, m, 'k-', 'LineWidth', 1.5)                          % MC mean
set(gca,'XScale','log','YScale','log')
xlabel('$\mathrm{Frequency\ [Hz]}$','Interpreter','latex')
ylabel('$|Z_R(f)|\ [\Omega]$','Interpreter','latex')
legend({'$\mathrm{Nominal}$', '$\mathrm{MC\ mean}$'}, ...
    'Interpreter','latex','Location','best')
title(sprintf('Resistor: Monte Carlo on $C_p$ ($N = %d$, $\\sigma/\\mu=%.0f\\%%$)', ...
      Nmc, 100*alpha_sigma), 'Interpreter','latex')
grid on
ylim([10^floor(log10(min(m(m>0)))) 10^ceil(log10(max(m+s)))])

save_fig('MC_Resistor_MeanStd');

% ---- Plot: PDF (normalized histograms) and CDF at 3 representative frequencies ----
figure
tiledlayout(3,2,'TileSpacing','compact','Padding','compact');

ax = gobjects(6,1);
for k = 1:6
    ax(k) = nexttile;
end

plot_pdf_cdf(ax(1), ax(2), ZR_low,  freq(i_low));
plot_pdf_cdf(ax(3), ax(4), ZR_mid,  freq(i_mid));
plot_pdf_cdf(ax(5), ax(6), ZR_high, freq(i_high));

save_fig('MC_Resistor_PDF_CDF', 16, 15);   % six panels: taller canvas


% ---- (Optional) numerical summary on screen ----
mean_low  = mean(ZR_low);  std_low  = std(ZR_low);
mean_mid  = mean(ZR_mid);  std_mid  = std(ZR_mid);
mean_high = mean(ZR_high); std_high = std(ZR_high);
fprintf('\nMonte Carlo |Z_R| stats (Cp_R ~ N(%g, %g^2)):\n', Cp_mu, Cp_sigma);
fprintf('  @ f_low = %.3g Hz:   mean = %.6g  std = %.6g\n',  freq(i_low),  mean_low,  std_low);
fprintf('  @ f_mid = %.3g Hz:   mean = %.6g  std = %.6g\n',  freq(i_mid),  mean_mid,  std_mid);
fprintf('  @ f_high = %.3g Hz:  mean = %.6g  std = %.6g\n',  freq(i_high), mean_high, std_high);


%% ===================== PCE (Hermite) on Cp_R and comparison with MC =====================
% Cp = mu + sigma*Xi, Xi ~ N(0,1). Orthonormal basis of normalized probabilists' Hermite polynomials.

% PCE settings
p_order   = 5;                    % PCE order (4 is often already optimal for a smooth 1D problem)
Ncoll     = 8*(p_order+1);        % collocation points for the regression (oversampled)
Ns_pce    = 20000;                % number of synthetic samples from the PCE for PDF/CDF

Cp_mu     = Cp_R;
Cp_sigma  = alpha_sigma * Cp_mu;

% --- Collocation samples (regression) ---
Xi_coll = randn(Ncoll,1);                         % Xi ~ N(0,1)
Cp_coll = Cp_mu + Cp_sigma*Xi_coll;

% Basis matrix Psi [Ncoll x (p+1)] with orthonormal bases phi_n
Psi = hermite_basis_norm(Xi_coll, p_order);       % phi_0 = 1, phi_1 = Xi, ...

% Model values (magnitude |Z_R|) at all collocation points:
% a matrix [Ncoll x nf] for the vector regression
G_coll = zeros(Ncoll, nf);
for i = 1:Ncoll
    Ceq_i = Cp_coll(i) + Ct;
    Z_R_i = 1i*omega.*Lt + R ./ (1 + 1i*omega*R*Ceq_i);
    G_coll(i,:) = abs(Z_R_i);
end

% --- Independent least-squares regression at each frequency ---
% Coefficients C : [(p+1) x nf]
C_pce = Psi \ G_coll;     % least-squares solution

% Moments from the PCE (orthonormal basis): mean = c0 ; var = sum_{n>=1} c_n^2
mean_pce = C_pce(1,:);                    % [1 x nf]
var_pce  = sum(C_pce(2:end,:).^2, 1);     % [1 x nf]
std_pce  = sqrt(var_pce);

% --- Comparison of mean/std with MC (already computed: mean_absZR, std_absZR) ---
figure; hold on
% The +-sigma band of the Monte Carlo is filled; that of the PCE is drawn
% with two dotted lines, so that one sees it falling on the edges of the former.
y_floor2 = min(mean_absZR(mean_absZR>0))/10;
fill([freq, fliplr(freq)], [max(mean_absZR-std_absZR,y_floor2), fliplr(mean_absZR+std_absZR)], ...
     [0.88 0.88 0.88], 'EdgeColor','none', ...
     'DisplayName','$\mathrm{MC:\ mean}\pm\sigma$');
plot(freq, mean_absZR, 'k--','LineWidth',1.4, ...
     'DisplayName','$\mathrm{MC\ mean}$');
plot(freq, mean_pce,   'b-', 'LineWidth',1.4, ...
     'DisplayName','$\mathrm{PCE\ mean}$');
% Close to the notch the PCE overestimates sigma and mean-sigma becomes
% negative: NaN is used, so that the curve is interrupted instead of
% distorting the axis scale.
pce_lo = mean_pce - std_pce;   pce_lo(pce_lo <= 0) = NaN;
plot(freq, pce_lo, 'b:', 'LineWidth',1.0, ...
     'DisplayName','$\mathrm{PCE:\ mean}\pm\sigma$');
plot(freq, mean_pce+std_pce,          'b:', 'LineWidth',1.0, ...
     'HandleVisibility','off');
set(gca,'XScale','log','YScale','log'); grid on
xlabel('$\mathrm{Frequency\ [Hz]}$','Interpreter','latex');
ylabel('$|Z_R|\ [\Omega]$','Interpreter','latex');
legend('Location','best','Interpreter','latex','AutoUpdate','off');
ylim([10^floor(log10(min(mean_absZR(mean_absZR>0)))) 10^ceil(log10(max(mean_absZR+std_absZR)))])
title(sprintf('Resistor: PCE vs MC ($p = %d$, $N_{\\mathrm{coll}} = %d$, $N_{\\mathrm{MC}} = %d$)', ...
      p_order, Ncoll, Nmc), 'Interpreter','latex');

save_fig('PCE_vs_MC_MeanStd');

% --- PDF/CDF from the PCE with ksdensity (only at the 3 representative frequencies) ---
Xi_s = randn(Ns_pce,1);                        % standard normal samples
Phi_s = hermite_basis_norm(Xi_s, p_order);     % [Ns_pce x (p+1)]

% Only the indices i_low, i_mid, i_high are used (as in the MC)
Ypce_low  = Phi_s * C_pce(:, i_low);
Ypce_mid  = Phi_s * C_pce(:, i_mid);
Ypce_high = Phi_s * C_pce(:, i_high);

% Kernel PDF and CDF with ksdensity, compared with the MC (ZR_low/mid/high)
figure
tiledlayout(3,2,'TileSpacing','compact','Padding','compact')

do_pdfcdf_compare(nexttile, nexttile, ZR_low,  Ypce_low,  freq(i_low));
do_pdfcdf_compare(nexttile, nexttile, ZR_mid,  Ypce_mid,  freq(i_mid));
do_pdfcdf_compare(nexttile, nexttile, ZR_high, Ypce_high, freq(i_high));

save_fig('PCE_vs_MC_PDF_CDF', 16, 15);   % six panels: taller canvas

% --- Numerical summary: mean/std at the 3 frequencies ---
fprintf('\nPCE vs MC (|Z_R|) stats at key freqs:\n');
fprintf('  f_low  = %.3g Hz:  mean_PCE = %.6g  std_PCE = %.6g   |  mean_MC = %.6g  std_MC = %.6g\n', ...
    freq(i_low),  mean_pce(i_low),  std_pce(i_low),  mean(ZR_low),  std(ZR_low));
fprintf('  f_mid  = %.3g Hz:  mean_PCE = %.6g  std_PCE = %.6g   |  mean_MC = %.6g  std_MC = %.6g\n', ...
    freq(i_mid),  mean_pce(i_mid),  std_pce(i_mid),  mean(ZR_mid),  std(ZR_mid));
fprintf('  f_high = %.3g Hz:  mean_PCE = %.6g  std_PCE = %.6g   |  mean_MC = %.6g  std_MC = %.6g\n', ...
    freq(i_high), mean_pce(i_high), std_pce(i_high), mean(ZR_high), std(ZR_high));
