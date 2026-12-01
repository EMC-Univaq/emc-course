% crosstalk_remedies.m
% How much each of the four classical remedies against crosstalk is worth,
% in decibels, on the line of the preceding worked exercise: the numbers and
% the result figure of the second worked exercise of the chapter on
% crosstalk.
%
% THE REFERENCE CASE.  Two AWG 22 wires (conductor radius rw = 0.32 mm,
% insulation outer diameter 1.6 mm) run parallel for L = 2 m, h = 20 mm
% above the metal floor of a cabinet, which is the reference conductor, with
% a horizontal separation s = 20 mm.  RS = 0 and RL = RNE = RFE = R.
%
% THE MODEL.  Every per-unit-length inductance is computed from the images
% of the wires in the plane (wide-separation approximation):
%
%     l_ii = (mu0/2/pi)*log(2*h_i/r_i)
%     l_ij = (mu0/4/pi)*log( ((xi-xj)^2+(hi+hj)^2) / ((xi-xj)^2+(hi-hj)^2) )
%
% and the capacitance matrix follows from C = L^(-1)/v^2, which holds because
% the medium is taken as air.  The near-end coupling coefficients are those
% of eq. (M_NE_FE) of the chapter.  The four remedies are:
%
%   (1) separation: s is increased, h and everything else unchanged;
%   (2) lowering the receiver wire: hR is reduced;
%   (3) twisting: the receiver wire is replaced by a
%       twisted pair of N loops (half twists) of length
%       LHT = L/N.  N is odd: the loops cancel in pairs
%       and one is left over, so that the inductive
%       coupling becomes (lm1-lm2)*LHT of one loop while
%       the capacitive coupling stays cmm*L.  With
%       balanced terminations the capacitive coupling
%       falls too, to the unbalance R*(cm1-cm2)*LHT/4
%       of the loop left over;
%   (4) shielding: the receiver wire is replaced by a shielded wire.  With
%       the shield grounded at one end the capacitive coupling disappears
%       and the inductive one is untouched; with the shield grounded at both
%       ends the inductive one is multiplied by SF = 1/(1+j*f/f0),
%       f0 = rS/(2*pi*lS).
%
% The script prints every number quoted in the exercise and redraws the
% figure (reduction of the near-end crosstalk against frequency for the two
% sets of terminations).
%
% Requires Lmat.m and dump_addplot.m.
% Runs under Octave and Matlab.

clear; close all;

mu0  = 4*pi*1e-7;
eps0 = 8.8541878128e-12;
c0   = 1/sqrt(mu0*eps0);
rhoc = 1.724e-8;        % resistivity of copper [ohm*m]

rw  = 0.32e-3;  hG = 20e-3;  s = 20e-3;  Lc = 2.0;  dins = 1.6e-3;

% --------------------------------------------------- the reference case
L2 = Lmat([0 s], [hG hG], [rw rw], mu0);
C2 = (mu0*eps0)*inv(L2);
lm0 = L2(1,2);  cm0 = -C2(1,2);  lG = L2(1,1);
ZC  = sqrt(lG/C2(1,1));
MNE = @(lm, cm, R) 0.5*lm*Lc./R + 0.5*R*cm*Lc;

fprintf('--- reference case -----------------------------------------\n');
fprintf('lm = %.4f uH/m, cm = %.4f pF/m, ZC = %.1f ohm\n', lm0*1e6, cm0*1e12, ZC);
for R = [50 1000]
  fprintf('R = %6.0f ohm : MNE_IND = %9.4f ns  MNE_CAP = %9.4f ns  MNE = %9.4f ns\n', ...
         R, 0.5*lm0*Lc/R*1e9, 0.5*R*cm0*Lc*1e9, MNE(lm0,cm0,R)*1e9);
end

% ------------------------------------------- (1) increasing the separation
fprintf('\n--- (1) separation -----------------------------------------\n');
fprintf('   s [mm]    lm [uH/m]   cm [pF/m]   dB(50)   dB(1k)\n');
for sv = [20 28.3 40 56.6 80 160 320]*1e-3
  Lx = Lmat([0 sv], [hG hG], [rw rw], mu0);
  Cx = (mu0*eps0)*inv(Lx);
  fprintf('%8.1f %12.5f %11.5f %8.2f %8.2f\n', sv*1e3, Lx(1,2)*1e6, -Cx(1,2)*1e12, ...
    20*log10(MNE(Lx(1,2),-Cx(1,2),50)/MNE(lm0,cm0,50)), ...
    20*log10(MNE(Lx(1,2),-Cx(1,2),1000)/MNE(lm0,cm0,1000)));
end
fprintf('asymptote for s >> 2h: lm -> (mu0/pi)*hG*hR/s^2, i.e. 12 dB per doubling\n');

% ------------------------------------ (2) lowering the receiver wire
fprintf('\n--- (2) height of the receiver wire ------------------------\n');
fprintf('  hR [mm]    lm [uH/m]   cm [pF/m]   dB(50)   dB(1k)\n');
for hv = [20 10 5 2 1]*1e-3
  Lx = Lmat([0 s], [hG hv], [rw rw], mu0);
  Cx = (mu0*eps0)*inv(Lx);
  fprintf('%8.1f %12.5f %11.5f %8.2f %8.2f\n', hv*1e3, Lx(1,2)*1e6, -Cx(1,2)*1e12, ...
    20*log10(MNE(Lx(1,2),-Cx(1,2),50)/MNE(lm0,cm0,50)), ...
    20*log10(MNE(Lx(1,2),-Cx(1,2),1000)/MNE(lm0,cm0,1000)));
end

% ----------------------------------------------------- (3) twisted pair
% The pair replaces the receiver wire; its two wires are dins apart.  The
% worst orientation of the loop is the radial one, in which one wire is
% nearer to the generator than the other: there the gradient of the flux
% density of IG is largest and so is lm1-lm2.
% N is odd: N-1 loops cancel in pairs, one is left over
% (with N even nothing would be left).
Nloops = 81;  LHT = Lc/Nloops;
x3 = [0, s+dins/2, s-dins/2];  h3 = [hG hG hG];  r3 = [rw rw rw];
L3 = Lmat(x3, h3, r3, mu0);
C3 = (mu0*eps0)*inv(L3);
lm1 = L3(1,2);  lm2 = L3(1,3);
cm1 = -C3(1,2);  cm2 = -C3(1,3);  cmm = 0.5*(cm1+cm2);
dlm = abs(lm1-lm2);  dcm = abs(cm1-cm2);
fprintf('\n--- (3) twisted pair ---------------------------------------\n');
fprintf('N = %d loops -> LHT = L/N = %.2f mm\n', ...
        Nloops, LHT*1e3);
fprintf('lm1 = %.5f uH/m, lm2 = %.5f uH/m, |lm1-lm2| = %.5f uH/m\n', ...
       lm1*1e6, lm2*1e6, dlm*1e6);
fprintf('cm1 = %.4f pF/m, cm2 = %.4f pF/m, mean cmm = %.4f pF/m (was %.4f pF/m\n', cm1*1e12, cm2*1e12, cmm*1e12, cm0*1e12);
fprintf('   for the single wire: the grounded companion intercepts part of the field)\n');
fprintf('mutual inductance  single wire %8.3f nH\n', lm0*Lc*1e9);
fprintf('                   straight pair %7.3f nH  (%.1f dB)\n', dlm*Lc*1e9, ...
       20*log10(dlm*Lc/(lm0*Lc)));
fprintf('                   twisted pair  %7.4f nH  (%.1f dB more, %.1f dB in all)\n', ...
       dlm*LHT*1e9, 20*log10(1/Nloops), 20*log10(dlm*LHT/(lm0*Lc)));
% Balanced terminations: the loop left over leaves its
% emf and the difference of the currents injected into
% its two wires, each wire seeing R/4 to the reference.
for R = [50 1000]
  mi_u = 0.5*dlm*LHT/R;  mc_u = 0.5*R*cmm*Lc;
  mc_b = 0.25*R*dcm*LHT;  ref = MNE(lm0, cm0, R);
  fprintf('R = %6.0f ohm : unbalanced MNE = ', R);
  fprintf('%9.5f ns (%+6.2f dB)\n', ...
          (mi_u+mc_u)*1e9, 20*log10((mi_u+mc_u)/ref));
  fprintf('   balanced: emf %.6f ns', mi_u*1e9);
  fprintf(' + unbalance %.6f ns', mc_b*1e9);
  fprintf(' = %.6f ns (%+6.2f dB)\n', ...
          (mi_u+mc_b)*1e9, 20*log10((mi_u+mc_b)/ref));
end

% --------------------------------------------------------- (4) shielding
Abraid = 1.2e-6;        % total cross-section of the braid [m^2]
rSH_g  = 1.1e-3;        % radius of the braid [m]
rS = rhoc/Abraid;       lS = mu0/(2*pi)*log(2*hG/rSH_g);
RSH = rS*Lc;            LSH = lS*Lc;
f0  = RSH/(2*pi*LSH);
fprintf('\n--- (4) shield ---------------------------------------------\n');
fprintf('rS = %.2f mohm/m -> RSH = %.2f mohm;  lS = %.4f uH/m -> LSH = %.4f uH\n', ...
       rS*1e3, RSH*1e3, lS*1e6, LSH*1e6);
fprintf('f0 = RSH/(2*pi*LSH) = rS/(2*pi*lS) = %.0f Hz (independent of the length)\n', f0);
SF = @(f) 1./sqrt(1+(f/f0).^2);
for ff = [1e3 3.18e3 1e4 1e5 1e6]
  fprintf('f = %8.0f Hz : |SF| = %10.3e (%7.2f dB)\n', ff, SF(ff), 20*log10(SF(ff)));
end
for R = [50 1000]
  fprintf('R = %6.0f ohm : one end grounded  MNE = %9.4f ns (%+6.2f dB)\n', ...
    R, 0.5*lm0*Lc/R*1e9, 20*log10((0.5*lm0*Lc/R)/MNE(lm0,cm0,R)));
  for ff = [1e3 1e5 1e6]
    fprintf('              both ends, f = %7.0f Hz : MNE = %10.5f ns (%+6.2f dB)\n', ...
      ff, 0.5*lm0*Lc/R*SF(ff)*1e9, 20*log10((0.5*lm0*Lc/R*SF(ff))/MNE(lm0,cm0,R)));
  end
end

% ---- frequency at which the double-grounded shield overtakes the
% unbalanced twisted pair, and the balanced one, at each R
fprintf('\n--- crossings of the shield (both ends) with the twisted pair ---\n');
for R = [50 1000]
  ref  = MNE(lm0, cm0, R);
  base = (0.5*lm0*Lc/R)/ref;
  mi_u = 0.5*dlm*LHT/R;  mc_u = 0.5*R*cmm*Lc;
  mc_b = 0.25*R*dcm*LHT;
  for tgt = [(mi_u+mc_u)/ref, (mi_u+mc_b)/ref]
    rat = tgt/base;
    if rat < 1
      fx = f0*sqrt(1/rat^2-1);
      fprintf('R = %6.0f ohm : target %+6.2f dB reached at f = %9.1f kHz\n', ...
             R, 20*log10(tgt), fx/1e3);
    else
      fprintf('R = %6.0f ohm : target %+6.2f dB never reached\n', R, 20*log10(tgt));
    end
  end
end

% ------------------------------------------------------- result figure
f = logspace(2, 7, 101);
sep = 80e-3;  Ls = Lmat([0 sep], [hG hG], [rw rw], mu0);  Cs = (mu0*eps0)*inv(Ls);
hlow = 5e-3;  Lh = Lmat([0 s], [hG hlow], [rw rw], mu0);  Ch = (mu0*eps0)*inv(Lh);
curves = {};
for R = [50 1000]
  ref = MNE(lm0, cm0, R);
  mi_u = 0.5*dlm*LHT/R;  mc_u = 0.5*R*cmm*Lc;
  mc_b = 0.25*R*dcm*LHT;
  c.sep  = 20*log10(MNE(Ls(1,2), -Cs(1,2), R)/ref)*ones(size(f));
  c.hlow = 20*log10(MNE(Lh(1,2), -Ch(1,2), R)/ref)*ones(size(f));
  c.twu  = 20*log10((mi_u+mc_u)/ref)*ones(size(f));
  c.twb  = 20*log10((mi_u+mc_b)/ref)*ones(size(f));
  c.sh1  = 20*log10((0.5*lm0*Lc/R)/ref)*ones(size(f));
  c.sh2  = 20*log10((0.5*lm0*Lc/R)*SF(f)/ref);
  c.R    = R;
  curves{end+1} = c;
end

fe = [f(1) f(end)];
for q = 1:2
  c = curves{q};
  fprintf('\n%%%%%% panel for R = %g ohm %%%%%%\n', c.R);
  dump_addplot('separation 20 -> 80 mm', fe, c.sep(1)*[1 1], 2);
  dump_addplot('hR 20 -> 5 mm',          fe, c.hlow(1)*[1 1], 2);
  dump_addplot('twisted, unbalanced',    fe, c.twu(1)*[1 1], 2);
  dump_addplot('twisted, balanced',      fe, c.twb(1)*[1 1], 2);
  dump_addplot('shield, one end',        fe, c.sh1(1)*[1 1], 2);
  dump_addplot('shield, both ends',      f,  c.sh2, 2);
end

figure(1);
for q = 1:2
  c = curves{q};
  subplot(2,1,q);
  semilogx(f, c.sep, 'k-', f, c.hlow, 'k--', f, c.twu, 'k:', ...
           f, c.twb, 'k-.', f, c.sh1, 'k-', f, c.sh2, 'k-', 'linewidth', 2);
  xlabel('$f$ [Hz]', 'Interpreter', 'latex');
  ylabel('reduction of NEXT [dB]', 'Interpreter', 'latex'); grid on;
  title(sprintf('$R = %g\\ \\Omega$', c.R), 'Interpreter', 'latex'); ylim([-70 5]);
  set(gca, 'TickLabelInterpreter', 'latex');
end
