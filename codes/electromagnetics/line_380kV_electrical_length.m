% line_380kV_electrical_length.m
%
% Electrical length of a 380 kV overhead line 300 km long (chapter on the
% elements of electromagnetics, Example "a 380 kV line 300 km long").
%
% The line is described by its positive-sequence parameters per unit length.
% The script computes the speed of propagation, the characteristic impedance,
% the wavelength and the electrical length at 50 Hz, the Ferranti effect and
% the charging current of the line energized with the receiving end open, and
% the ratio between the harmonic voltage at the open end and that at the
% sending end, for the lossless line, for the line with its resistance and
% for the nominal pi model:
%
%   lossless line      V_R/V_S = 1/cos(h*theta)
%   line with R'       V_R/V_S = 1/cosh(gamma*l), gamma = sqrt((R'+jwL')jwC')
%   nominal pi model   V_R/V_S = 1/(1 - (h*theta)^2/2)
%
% It prints the values of the tables of the example and draws the figure of
% the ratio against the harmonic order; it also writes the pgfplots
% coordinates of that figure to line_380kV_electrical_length.pgf.
%
% Requires: fig_style.m, save_fig.m (folder common)
%
% Runs under Octave and Matlab.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here); addpath([here filesep '..' filesep 'common']);

U    = 380e3;          % nominal line-to-line voltage [V]
f    = 50;             % frequency [Hz]
ell  = 300;            % length [km]
Lp   = 0.83e-3;        % inductance per unit length [H/km]
Cp   = 13.8e-9;        % capacitance per unit length [F/km]
Rp   = 0.02;           % resistance per unit length [ohm/km]
c0   = 299792.458;     % speed of light [km/s]

v     = 1/sqrt(Lp*Cp);          % [km/s]
Zc    = sqrt(Lp/Cp);            % [ohm]
lam   = v/f;                    % [km]
theta = 2*pi*ell/lam;           % [rad]
Vs    = U/sqrt(3);              % phase-to-ground voltage [V]

fprintf('speed v = %.0f km/s = %.3f c\n', v, v/c0);
fprintf('characteristic impedance Zc = %.1f ohm\n', Zc);
fprintf('wavelength at %g Hz = %.0f km, l/lambda = %.4f\n', f, lam, ell/lam);
fprintf('electrical length theta = %.2f deg\n', theta*180/pi);
fprintf('open-end voltage ratio: line %.4f, nominal pi model %.4f\n', ...
        1/cos(theta), 1/(1-theta^2/2));
Ich = Vs*tan(theta)/Zc;
fprintf('charging current %.0f A, three-phase reactive power %.0f Mvar\n', ...
        Ich, 3*Vs*Ich/1e6);
fprintf('length of a quarter-wave line %.0f km\n', lam/4);
fprintf('resonance: line h_r = %.2f, nominal pi model h_r = %.2f\n\n', ...
        pi/(2*theta), sqrt(2)/theta);

% ---- table against the harmonic order -------------------------------------
fprintf('%3s %10s %10s %10s %10s\n', 'h', 'h*theta', 'lossless', 'with R''', 'pi model');
for h = 1:5
    w  = 2*pi*f*h;
    g  = sqrt((Rp + 1i*w*Lp)*(1i*w*Cp));
    fprintf('%3d %10.1f %10.3f %10.3f %10.3f\n', h, h*theta*180/pi, ...
            abs(1/cos(h*theta)), abs(1/cosh(g*ell)), abs(1/(1-(h*theta)^2/2)));
end

% ---- figure -----------------------------------------------------------------
hs  = linspace(1, 10, 451);
rlo = zeros(size(hs));  rpi = zeros(size(hs));
for k = 1:numel(hs)
    w = 2*pi*f*hs(k);
    g = sqrt((Rp + 1i*w*Lp)*(1i*w*Cp));
    rlo(k) = abs(1/cosh(g*ell));
    rpi(k) = abs(1/(1-(hs(k)*theta)^2/2));
end
rlo = min(rlo, 200);  rpi = min(rpi, 200);

try, fig_style(); catch, end
figure(1); clf;
semilogy(hs, rlo, 'k-'); hold on;
semilogy(hs, rpi, 'k--');
grid on; xlim([1 10]); ylim([0.2 200]);
xlabel('harmonic order $h$'); ylabel('$|V_R/V_S|$');
legend({'line, with $R''$', 'nominal $\pi$ model'}, 'Location', 'northeast');
try, save_fig('line_380kV_electrical_length'); catch, end

fid = fopen('line_380kV_electrical_length.pgf', 'w');
fprintf(fid, '%% line, with R''\n\\addplot coordinates {');
fprintf(fid, '(%.3g,%.4g) ', [hs; rlo]);  fprintf(fid, '};\n');
fprintf(fid, '%% nominal pi model\n\\addplot coordinates {');
fprintf(fid, '(%.3g,%.4g) ', [hs; rpi]);  fprintf(fid, '};\n');
fclose(fid);
fprintf('\npgfplots coordinates written to line_380kV_electrical_length.pgf\n');
