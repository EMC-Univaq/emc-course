% dB_budget_two_sources.m
%
% Decibel arithmetic of a radiated emission measurement (Exercise of the chapter
% "Introduction to Electromagnetic Compatibility").
%
% A product is measured at r = 10 m, at f = 180 MHz. With module A alone the
% receiver reads P_A = -90 dBm; with module B alone it reads V_B = 12.8 dBuV.
% The biconical antenna has an antenna factor AF = 13.2 dB/m and the cable
% attenuates by a_c = 2.2 dB. The limit of EN 55032 for class B equipment
% between 30 and 230 MHz is 30 dBuV/m at 10 m.
%
% The script prints every number quoted in the exercise and draws the field at
% the antenna as a function of the phase difference between the two
% contributions, which is the figure of the result.
%
% Inclusion width in the notes: \linewidth (12,1 cm), hence a canvas of 16 cm.

clear
clc
close all

% ---------------------------------------------------------------- data
PA   = -90.0;      % dBm,  module A alone
VB   =  12.8;      % dBuV, module B alone
AF   =  13.2;      % dB/m, antenna factor of the biconical antenna
ac   =   2.2;      % dB,   attenuation of the connecting cable
Elim =  30.0;      % dBuV/m, EN 55032 class B at 10 m, 30-230 MHz
R50  =  50;  R75 = 75;

% -------------------------------------------- (a) dBm -> dBuV on 50 ohm
K50 = 10*log10(R50) + 90;      % the constant of eq. (dBm_dBuV)
K75 = 10*log10(R75) + 90;
fprintf('(a) 10log10(R)+90 : R = 50 ohm -> %7.3f dB   (rounded to 107 in the text)\n', K50);
fprintf('                    R = 75 ohm -> %7.3f dB   difference %5.3f dB\n', K75, K75-K50);
VA = PA + 107;
fprintf('    V_A = %5.2f dBuV = %6.4f uV\n', VA, 10^(VA/20));
IA = VA - 20*log10(R50);
fprintf('    same reading as a current : %6.2f dBuA = %6.4f uA\n', IA, 10^(IA/20));
fprintf('    the same -90 dBm on a 75 ohm input would be %5.2f dBuV\n', PA + K75);

% ------------------------------------- (b) a voltage ratio and a power ratio
dV = VA - VB;
fprintf('\n(b) V_A/V_B = %6.4f (%4.2f dB with 20log),  P_A/P_B = %6.4f (%4.2f dB with 10log)\n', ...
       10^(dV/20), dV, 10^(dV/10), dV);
fprintf('    20log10(P_A/P_B) = %5.3f dB : exactly twice the right answer\n', 20*log10(10^(dV/10)));

% --------------------------------------------------- (c) adding the two
va = 10^(VA/20);  vb = 10^(VB/20);          % uV
vinc  = sqrt(va^2 + vb^2);                  % uncorrelated: add in power
vcoh  = va + vb;                            % coherent, in phase
vanti = abs(va - vb);                       % coherent, in antiphase
fprintf('\n(c) uncorrelated : %6.4f uV = %5.2f dBuV  (+%4.2f dB over A alone)\n', ...
       vinc, 20*log10(vinc), 20*log10(vinc)-VA);
fprintf('    in phase      : %6.4f uV = %5.2f dBuV  (+%4.2f dB over A alone)\n', ...
       vcoh, 20*log10(vcoh), 20*log10(vcoh)-VA);
fprintf('    in antiphase  : %6.4f uV = %5.2f dBuV\n', vanti, 20*log10(vanti));
fprintf('    coherent - uncorrelated = %5.3f dB ; for two equal contributions ', ...
       20*log10(vcoh)-20*log10(vinc));
fprintf('%5.3f and %5.3f dB\n', 20*log10(sqrt(2)), 20*log10(2));
fprintf('    spread between the two coherent extremes = %5.2f dB\n', ...
       20*log10(vcoh)-20*log10(vanti));

% ------------------------------------------- (d) voltage -> field, verdict
names = {'uncorrelated','in phase','in antiphase'};
vals  = [vinc vcoh vanti];
fprintf('\n(d) E = V + AF + a_c = V + %4.1f dB\n', AF+ac);
for k = 1:3
   E = 20*log10(vals(k)) + AF + ac;
   fprintf('    %-13s E = %5.2f dBuV/m = %5.2f uV/m   margin = %+5.2f dB\n', ...
          names{k}, E, 10^((E-120)/20)*1e6, Elim-E);
end
Vneed = 10^((Elim-AF-ac)/20);
fprintf('    the limit corresponds to %6.4f uV = %5.2f dBuV at the receiver\n', ...
       Vneed, 20*log10(Vneed));

% ------------------------- (e) the verdict as a function of the phase
cphi = (Vneed^2 - va^2 - vb^2)/(2*va*vb);
phic = acosd(cphi);
fprintf('\n(e) the two contributions give exactly the limit at phi = %6.2f deg\n', phic);
fprintf('    fraction of a uniformly distributed phase that passes = %5.1f %%\n', ...
       100*(180-phic)/180);

phi = linspace(0,180,721);
E   = 20*log10(abs(va + vb*exp(1i*phi*pi/180))) + AF + ac;
figure
plot(phi, E, 'k-', phi, Elim*ones(size(phi)), 'k--')
xlabel('$\varphi$ [deg]', 'Interpreter', 'latex')
ylabel('$E$ [dB$\mu$V/m] at $10$ m', 'Interpreter', 'latex')
grid on
set(gca, 'TickLabelInterpreter', 'latex')
fprintf('\n    pgfplots coordinates of E(phi), one every 5 degrees:\n    ');
for k = 1:20:length(phi)
   fprintf('(%.1f,%.2f) ', phi(k), E(k));
end
fprintf('\n');
