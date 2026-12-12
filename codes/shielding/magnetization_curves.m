% magnetization_curves.m
% Typical magnetization curves B(H) of five alloys used for magnetic shields:
% VACOPERM 100, MUMETALL, VITROVAC 6025 X, PERMENORM 5000 H3 and
% PERMENORM 3601 K3.
%
% Measured curves for these alloys are not available, so the figure of the
% notes is NOT a set of measurements: each curve is the two-parameter
% Frohlich-Kennelly law
%
%     B(H) = mu0*H + (mur-1)*mu0*H / ( 1 + (mur-1)*mu0*H/Js )
%
% built on the two catalogue numbers that a manufacturer publishes for every
% soft magnetic alloy, the permeability and the saturation polarization Js.
% The law is the simplest one that is exact in both limits: its slope at the
% origin is mur*mu0 and its polarization tends to Js when H grows, so the two
% features that matter for a shield - how steeply the material magnetizes and
% where it gives up - are reproduced by construction.  The permeability used
% here is the MAXIMUM one and not the initial one, because the knee of the
% real curve is governed by mu_max; below the knee the model is therefore
% optimistic, as it ignores the Rayleigh region.
%
% Data: VACUUMSCHMELZE, "Soft Magnetic Materials and Semi-finished Products",
% product information PHT-001; the saturation polarization of the Co-based
% amorphous VITROVAC 6025 is quoted there as 0.53...0.59 T, 0.55 T is used.
% The H3 and K3 grades differ from the tabulated ones (H2, K5) in the heat
% treatment and hence in the permeability, not in the composition, so Js is
% the value of the alloy family and mu_max is uncertain by a factor of about
% two.  The curves are therefore typical of the CLASS, not of a batch.
%
% The script prints the numbers quoted in the text and redraws the figure
% "Magnetization characteristics of materials used for magnetic shields".
%
% Runs under Octave and Matlab.

clear; close all;
addpath([fileparts(mfilename('fullpath')) filesep '..' filesep 'common']);

mu0 = 4*pi*1e-7;

%  name                              mu_max      Js [T]
mat = { 'VACOPERM 100',              350000,     0.74 ;
        'MUMETALL',                  250000,     0.80 ;
        'VITROVAC 6025 X',           200000,     0.55 ;
        'PERMENORM 5000 H3',          90000,     1.55 ;
        'PERMENORM 3601 K3',          50000,     1.30 };

H = logspace(-1, 4, 161);          % [A/m]   (1e-3 ... 1e2 A/cm)

fprintf('Frohlich-Kennelly curves, B(H) = mu0*H + (mur-1)*mu0*H/(1+(mur-1)*mu0*H/Js)\n\n');
fprintf('%-20s %9s %7s %10s %10s %10s\n', ...
        'alloy','mu_max','Js [T]','H_knee','H_knee','B(1 A/cm)');
fprintf('%-20s %9s %7s %10s %10s %10s\n', ...
        ' ',' ',' ','[A/m]','[A/cm]','[T]');

B = zeros(numel(mat(:,1)), numel(H));
for k = 1:size(mat,1)
  mur = mat{k,2};  Js = mat{k,3};
  B(k,:) = mu0*H + (mur-1)*mu0*H ./ (1 + (mur-1)*mu0*H/Js);
  Hk  = Js/((mur-1)*mu0);                       % knee: (mur-1)*mu0*Hk = Js
  Bk  = mu0*100 + (mur-1)*mu0*100/(1+(mur-1)*mu0*100/Js);   % at 1 A/cm = 100 A/m
  fprintf('%-20s %9d %7.2f %10.3g %10.4f %10.4f\n', mat{k,1}, mur, Js, Hk, Hk/100, Bk);
end

% --- the trade-off quoted in the caption ---------------------------------
fprintf('\nthe trade-off, read on the curves:\n');
Href = [1 10 100 1000];                                   % [A/m]
fprintf('%-20s', 'H [A/m] ->');  fprintf('%10g', Href);  fprintf('\n');
for k = 1:size(mat,1)
  mur = mat{k,2};  Js = mat{k,3};
  Bref = mu0*Href + (mur-1)*mu0*Href./(1+(mur-1)*mu0*Href/Js);
  fprintf('%-20s', mat{k,1});  fprintf('%10.4f', Bref);  fprintf('\n');
end
k1 = 1; k5 = 5;
fprintf('\nat H = 1 A/m  %s gives %.3f T, %.0f times %s\n', ...
    mat{k1,1}, mu0+(mat{k1,2}-1)*mu0/(1+(mat{k1,2}-1)*mu0/mat{k1,3}), ...
    (mu0+(mat{k1,2}-1)*mu0/(1+(mat{k1,2}-1)*mu0/mat{k1,3})) / ...
    (mu0+(mat{k5,2}-1)*mu0/(1+(mat{k5,2}-1)*mu0/mat{k5,3})), mat{k5,1});
fprintf('at H = 1000 A/m the order is reversed: %s %.2f T against %s %.2f T\n', ...
    mat{k5,1}, mu0*1000+(mat{k5,2}-1)*mu0*1000/(1+(mat{k5,2}-1)*mu0*1000/mat{k5,3}), ...
    mat{k1,1}, mu0*1000+(mat{k1,2}-1)*mu0*1000/(1+(mat{k1,2}-1)*mu0*1000/mat{k1,3}));

% --- collapse of the differential permeability ---------------------------
fprintf('\ndifferential permeability mu_d/mu0 = dB/dH / mu0, and its collapse:\n');
fprintf('%-20s', 'H [A/m] ->');  fprintf('%10g', Href);  fprintf('\n');
for k = 1:size(mat,1)
  mur = mat{k,2};  Js = mat{k,3};
  mud = 1 + (mur-1)./(1+(mur-1)*mu0*Href/Js).^2;
  fprintf('%-20s', mat{k,1});  fprintf('%10.0f', mud);  fprintf('\n');
end
mur = mat{2,2}; Js = mat{2,3};
fprintf('mu-metal at H = 10 A/m: mu_d/mu0 = %.0f, i.e. mu_max divided by %.1f\n', ...
        1+(mur-1)/(1+(mur-1)*mu0*10/Js)^2, mur/(1+(mur-1)/(1+(mur-1)*mu0*10/Js)^2));
% the 47 dB of 1 mm of mu-metal at 50 Hz are computed
% with the mu_r = 1e5 of the table of materials, so
% they scale as sqrt(mu_d/1e5), not as sqrt(mu_d/mu_max)
mud10 = 1+(mur-1)/(1+(mur-1)*mu0*10/Js)^2;
fprintf('A_dB grows as sqrt(mu): the 47 dB of 1 mm\n');
fprintf('of mu-metal at 50 Hz (mu_r = 1e5) become\n');
fprintf('%.1f dB in a field of 10 A/m\n', ...
        47.26*sqrt(mud10/1e5));

% --- figure --------------------------------------------------------------
try, fig_style(); catch, end
figure(1); clf;
sty = {'-','--','-.',':','-'};
for k = 1:size(mat,1)
  loglog(H, B(k,:), sty{k}, 'Color', [0 0 0], 'LineWidth', 1.4); hold on;
end
grid on; xlabel('$H\ [\mathrm{A/m}]$'); ylabel('$B\ [\mathrm{T}]$');
axis([1e-1 1e4 1e-3 3]);
legend(mat(:,1), 'Location', 'southeast');
try, save_fig('magnetization_curves'); catch, end

% --- pgfplots coordinates ------------------------------------------------
fid = fopen('magnetization_curves.pgf','w');
for k = 1:size(mat,1)
  fprintf(fid,'%% %s\n\\addplot coordinates {', mat{k,1});
  fprintf(fid,'(%.6g,%.6g) ', [H; B(k,:)]);
  fprintf(fid,'};\n\\addlegendentry{%s}\n', mat{k,1});
end
fclose(fid);
fprintf('\npgfplots coordinates written to magnetization_curves.pgf\n');
