% enclosure_three_requirements.m
% Choice of material and thickness for an instrumentation enclosure that has
% to meet three shielding requirements at three very different frequencies.
%
% THE PROBLEM.  The wall of the enclosure must give
%
%   (i)    SE >= 30 dB at   50 Hz  against a magnetic near-field source at
%          r = 0.30 m, which produces B = 50 uT on the wall;
%   (ii)   SE >= 60 dB at  500 kHz against the same source geometry;
%   (iii)  SE >= 80 dB at  300 MHz against a plane wave,
%
% with single sheets of at most 1 mm and a total wall of at most 1.5 mm.
% The candidates are the four materials of Table "Physical properties of
% materials commonly used for shields": copper, aluminum, steel, mu-metal.
%
% THE MODEL.  The shield is treated as the chapter treats it, as a cascade of
% transmission-line sections: for a single layer
%
%   SE_dB = R_dB + A_dB + B_dB ,   eta_S = sqrt(j w mu/sigma),
%                                  m_S   = sqrt(j w mu sigma),
%
% with the wave impedance Z_W of the incident field in place of eta_0 in the
% reflection and multiple-reflection terms.  For the magnetic near field
% Z_W = j w mu0 r; for the plane wave Z_W = eta_0.  The two-layer wall uses
% the expressions of the section on multilayer planar shields.  The exact
% expressions are used everywhere, never the approximate ones, and the result
% is cross-checked against a direct ABCD cascade of the layers.
%
% TWO CORRECTIONS THAT THE CHAPTER ASKS FOR AND THE FORMULAS DO NOT CONTAIN.
% First, the permeability of a ferromagnetic material is not constant with
% frequency: the first-order model of the figure on the spectra of mu_r,
% mu_r(f) = mu_i/(1+j f/f_r) with mu_i*f_r = const (Snoek's law), is read off
% that figure as mu_i*f_r = 1.5e8 Hz and is written here in the form
% mu_r = 1 + (mu_i-1)/(1+j f/f_r), which tends to unity and not to zero at
% high frequency.  Second, the permeability is the slope of the magnetisation
% curve at the working point: the differential permeability of the
% Frohlich-Kennelly law of the figure on magnetisation curves is used to
% check saturation and to correct mu_r at 50 Hz.
%
% The script prints every number quoted in the exercise, checks the limiting
% cases, redraws the figure and writes its pgfplots coordinates.
%
% Requires: mur_f.m, se1.m, se_two_layers.m, se_cascade.m
%
% Runs under Octave and Matlab.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here); addpath([here filesep '..' filesep 'common']);

mu0  = 4*pi*1e-7;
eps0 = 8.8541878128e-12;
c0   = 1/sqrt(mu0*eps0);
eta0 = sqrt(mu0/eps0);

SNOEK = 1.5e8;                 % mu_i*f_r, read off the mu_r(f) figure
r     = 0.30;                  % distance of the source [m]
Bsrc  = 50e-6;                 % flux density of the 50 Hz source on the wall
Hsrc  = Bsrc/mu0;

%  name          sigma [S/m]   mu_r    B_s [T]   (B_s from the alloy table)
mat = { 'Copper',    5.8e7,    1,      NaN ;
        'Aluminum',  2.8e7,    1,      NaN ;
        'Steel',     2.2e6,    5e3,    2.15 ;
        'Mu-metal',  1.5e6,    1e5,    0.65 };

etaS = @(f,sg,mu) sqrt(1i*2*pi*f*mu/sg);
mS   = @(f,sg,mu) sqrt(1i*2*pi*f*mu*sg);
dP   = @(f,sg,mu) 1./real(mS(f,sg,mu));

% ---- relative permeability corrected for relaxation (Snoek): mur_f.m ----

% ---- Frohlich-Kennelly: induction and differential permeability ---------
FKB   = @(H, murmax, Js) mu0*H + (murmax-1)*mu0*H./(1+(murmax-1)*mu0*H/Js);
FKmud = @(H, murmax, Js) 1 + (murmax-1)./(1+(murmax-1)*mu0*H/Js).^2;

% ---- single layer, exact R, A, B: se1.m --------------------------------
% ---- two layers, expressions of the multilayer section: se_two_layers.m
% ---- independent check, ABCD cascade: se_cascade.m ---------------------

fprintf('eta_0 = %.2f ohm, c_0 = %.4e m/s\n', eta0, c0);
fprintf('50 Hz source: B = %.0f uT on the wall -> H = %.1f A/m\n', 1e6*Bsrc, Hsrc);
fprintf('near/far boundary at r = %.2f m : f = c0/(2 pi r) = %.3g Hz\n\n', r, c0/(2*pi*r));

req = { '50 Hz  near field',   50,   1i*2*pi*50*mu0*r,   30 ;
        '500 kHz near field',  5e5,  1i*2*pi*5e5*mu0*r,  60 ;
        '300 MHz plane wave',  3e8,  eta0,               80 };

% ================= 1. the four candidates, 1 mm =========================
fprintf('--- single materials, d = 1 mm (small-signal permeability) ---\n');
fprintf('%-11s %-19s %9s %8s %10s %8s %9s\n', ...
        'material','requirement','dP [mm]','R [dB]','A [dB]','B [dB]','SE [dB]');
for k = 1:size(mat,1)
  for q = 1:size(req,1)
    f = req{q,2}; ZW = req{q,3}; sg = mat{k,2};
    mu = mu0*mur_f(mat{k,3}, f, SNOEK);
    [R,A,B,S] = se1(f, sg, mu, 1e-3, ZW);
    ok = ''; if S < req{q,4}, ok = 'FAIL'; else ok = 'ok'; end
    fprintf('%-11s %-19s %9.4g %8.1f %10.1f %8.2f %9.1f %s\n', ...
            mat{k,1}, req{q,1}, 1e3*dP(f,sg,mu), R, A, B, S, ok);
    assert(abs(S-se_cascade(f,{sg,mu,1e-3},ZW)) < 1e-6);
  end
end

% ================= 2. thickness needed at 50 Hz =========================
fprintf('\n--- thickness each single material needs for 30 dB at 50 Hz ---\n');
ZW50 = 1i*2*pi*50*mu0*r;
for k = 1:size(mat,1)
  sg = mat{k,2}; mu = mu0*mur_f(mat{k,3}, 50, SNOEK);
  lo = 1e-6; hi = 0.3;
  for it = 1:100
    mid = 0.5*(lo+hi);
    [~,~,~,S] = se1(50, sg, mu, mid, ZW50);
    if S < 30, lo = mid; else hi = mid; end
  end
  fprintf('  %-11s d = %7.2f mm\n', mat{k,1}, 1e3*0.5*(lo+hi));
end

% ================= 3. saturation at 50 Hz ===============================
fprintf('\n--- working point of the two ferromagnetic candidates in H = %.1f A/m ---\n', Hsrc);
for k = 3:4
  murmax = mat{k,3}; Js = mat{k,4};
  Bw = FKB(Hsrc, murmax, Js); md = FKmud(Hsrc, murmax, Js);
  fprintf('  %-9s B = %.3f T (%.0f%% of Bs = %.2f T), mu_d = %.0f instead of %.0f\n', ...
          mat{k,1}, Bw, 100*Bw/Js, Js, md, murmax);
  for d = [1e-3 1.5e-3]
    [R,A,B,S] = se1(50, mat{k,2}, mu0*md, d, ZW50);
    fprintf('           d = %.1f mm saturated: dP = %.3f mm, R = %.2f, A = %.2f, SE = %.1f dB\n', ...
            1e3*d, 1e3*dP(50,mat{k,2},mu0*md), R, A, S);
  end
end

% ================= 4. the two-layer wall ================================
fprintf('\n--- wall of 1 mm steel outside + 0.5 mm mu-metal inside ---\n');
mud_st = FKmud(Hsrc, mat{3,3}, mat{3,4});
[~,~,~,SEout] = se1(50, mat{3,2}, mu0*mud_st, 1e-3, ZW50);
Hin = Hsrc/10^(SEout/20);
mud_mu = FKmud(Hin, mat{4,3}, mat{4,4});
fprintf('  outer layer alone: mu_d = %.0f, SE = %.2f dB -> H on the inner layer = %.2f A/m\n', ...
        mud_st, SEout, Hin);
fprintf('  inner layer: B = %.3f T (%.0f%% of Bs), mu_d = %.0f instead of %.0f\n', ...
        FKB(Hin, mat{4,3}, mat{4,4}), 100*FKB(Hin,mat{4,3},mat{4,4})/mat{4,4}, ...
        mud_mu, mat{4,3});
fprintf('  interface reflection 20log10|(1+etaS2/etaS1)/2| = %.2f dB\n', ...
        20*log10(abs((1+etaS(50,mat{4,2},mu0*mud_mu)/etaS(50,mat{3,2},mu0*mud_st))/2)));
for q = 1:size(req,1)
  f = req{q,2}; ZW = req{q,3};
  if f == 50
    mu1 = mu0*mud_st;  mu2 = mu0*mud_mu;
  else
    mu1 = mu0*mur_f(mat{3,3}, f, SNOEK);  mu2 = mu0*mur_f(mat{4,3}, f, SNOEK);
  end
  [R,A,B,S] = se_two_layers(f, mat{3,2}, mu1, 1e-3, mat{4,2}, mu2, 0.5e-3, ZW);
  fprintf('  %-19s R = %7.1f, A = %9.1f, B = %6.2f, SE = %9.1f dB (target %d)\n', ...
          req{q,1}, R, A, B, S, req{q,4});
  assert(abs(S-se_cascade(f,{mat{3,2},mu1,1e-3; mat{4,2},mu2,0.5e-3},ZW)) < 1e-6);
end

% ================= 5. the far-field reflection ranking ==================
fprintf('\n--- reflection term at 300 MHz, plane wave ---\n');
for k = 1:size(mat,1)
  muS = mu0*mur_f(mat{k,3}, 3e8, SNOEK);
  [Rs,As] = se1(3e8, mat{k,2}, muS, 1e-3, eta0);
  fprintf('  %-11s |mu_r| = %5.2f : R = %6.2f dB, A(1 mm) = %8.4g dB', ...
          mat{k,1}, abs(mur_f(mat{k,3},3e8,SNOEK)), Rs, As);
  if mat{k,3} > 1
    [Rc,Ac] = se1(3e8, mat{k,2}, mu0*mat{k,3}, 1e-3, eta0);
    fprintf('   | with the catalogue mu_r: R = %6.2f dB, A = %.3g dB', Rc, Ac);
  end
  fprintf('\n');
end

% ================= 6. reflection at 500 kHz, both permeabilities ========
fprintf('\n--- reflection term at 500 kHz, magnetic near field at r = %.2f m ---\n', r);
ZWk = 1i*2*pi*5e5*mu0*r;
fprintf('  |Z_WH| = %.4g ohm\n', abs(ZWk));
for k = 1:size(mat,1)
  muS = mu0*mur_f(mat{k,3}, 5e5, SNOEK);
  Rs = se1(5e5, mat{k,2}, muS, 1e-3, ZWk);
  fprintf('  %-11s |eta_S| = %9.4g ohm, R = %6.2f dB', mat{k,1}, abs(etaS(5e5,mat{k,2},muS)), Rs);
  if mat{k,3} > 1
    Rc = se1(5e5, mat{k,2}, mu0*mat{k,3}, 1e-3, ZWk);
    fprintf('   | catalogue mu_r: |eta_S| = %.4g ohm, R = %6.2f dB', ...
            abs(etaS(5e5,mat{k,2},mu0*mat{k,3})), Rc);
  end
  fprintf('\n');
end

% ================= 7. the figure ========================================
fa = logspace(1, 6, 51);                     % panel (a): near field
fb = logspace(6, 9, 31);                     % panel (b): plane wave
SEa = zeros(size(mat,1)+1, numel(fa));
Rb  = zeros(size(mat,1)+1, numel(fb));
for k = 1:size(mat,1)
  for i = 1:numel(fa)
    mu = mu0*mur_f(mat{k,3}, fa(i), SNOEK);
    [~,~,~,S] = se1(fa(i), mat{k,2}, mu, 1e-3, 1i*2*pi*fa(i)*mu0*r);
    SEa(k,i) = min(S, 1500);
  end
  for i = 1:numel(fb)
    mu = mu0*mur_f(mat{k,3}, fb(i), SNOEK);
    Rb(k,i) = se1(fb(i), mat{k,2}, mu, 1e-3, eta0);
  end
end
for i = 1:numel(fa)
  mu1 = mu0*mur_f(mat{3,3}, fa(i), SNOEK);  mu2 = mu0*mur_f(mat{4,3}, fa(i), SNOEK);
  [~,~,~,S] = se_two_layers(fa(i), mat{3,2}, mu1, 1e-3, mat{4,2}, mu2, 0.5e-3, 1i*2*pi*fa(i)*mu0*r);
  SEa(end,i) = min(S, 1500);
end
for i = 1:numel(fb)
  mu1 = mu0*mur_f(mat{3,3}, fb(i), SNOEK);  mu2 = mu0*mur_f(mat{4,3}, fb(i), SNOEK);
  Rb(end,i) = se_two_layers(fb(i), mat{3,2}, mu1, 1e-3, mat{4,2}, mu2, 0.5e-3, eta0);
end

try, fig_style(); catch, end
figure(1); clf;
subplot(2,1,1);
sty = {'-','--',':','-.','-'};
for k = 1:size(SEa,1)
  loglog(fa, SEa(k,:), sty{k}, 'Color', [0 0 0]); hold on;
end
grid on; xlabel('$f\ [\mathrm{Hz}]$'); ylabel('$SE_{dB}$');
legend([mat(:,1)', {'steel+mu-metal'}], 'Location', 'northwest');
subplot(2,1,2);
for k = 1:size(Rb,1)
  semilogx(fb, Rb(k,:), sty{k}, 'Color', [0 0 0]); hold on;
end
grid on; xlabel('$f\ [\mathrm{Hz}]$'); ylabel('$R_{dB}$');
try, save_fig('enclosure_three_requirements'); catch, end

nm = [mat(:,1)', {'steel + mu-metal'}];
fid = fopen('enclosure_three_requirements.pgf','w');
fprintf(fid,'%%%% panel (a): SE against a magnetic near-field source at r = %g m\n', r);
for k = 1:size(SEa,1)
  fprintf(fid,'\\addplot coordinates {');
  fprintf(fid,'(%.4g,%.4g) ', [fa; SEa(k,:)]);
  fprintf(fid,'};\n\\addlegendentry{%s}\n', nm{k});
end
fprintf(fid,'%%%% panel (b): reflection term against a plane wave\n');
for k = 1:size(Rb,1)
  fprintf(fid,'\\addplot coordinates {');
  fprintf(fid,'(%.4g,%.4g) ', [fb; Rb(k,:)]);
  fprintf(fid,'};\n\\addlegendentry{%s}\n', nm{k});
end
fclose(fid);
fprintf('\npgfplots coordinates written to enclosure_three_requirements.pgf\n');
