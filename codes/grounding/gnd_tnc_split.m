% gnd_tnc_split.m
%
% How much of the load return current a TN-C system puts
% into the structure of a building (Chapter on grounding
% and bonding).
%
% In a TN-C system one conductor is both neutral and
% protective earth, so it carries the load return current,
% and it is bonded to the structure at every point at
% which exposed conductive parts are grounded. The return
% current therefore divides between the PEN conductor and
% every parallel metallic path. The script evaluates the
% division for an ordinary case and the magnetic field
% that results, and repeats it over a range of cable sizes
% and distances so that the result can be seen not to
% depend on the particular numbers chosen.
%
% Produces gnd_tnc_split.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

rho_cu = 1.72e-8;
mu0    = 4*pi*1e-7;
w      = 2*pi*50;

% distance from board to load [m]
len  = 50;
S    = 25e-6;                    % PEN cross-section [m^2]
Iload = 100;                     % load current [A]
% inductance per meter of the cable route
Lpu  = 0.8e-6;
% resistance of the structural path
Rstr = 10e-3;
% inductance of the structural path
Lstr = 0.4e-6*len;

Zpen = rho_cu*len/S + 1j*w*Lpu*len;
Zstr = Rstr + 1j*w*Lstr;
share = abs(Zpen/(Zpen + Zstr));

fprintf(['\nPEN  %4.0f mm2 over %2.0f m : R = %5.1f ' ...
    'mohm, wL = %5.1f mohm, '], ...
        S*1e6, len, real(Zpen)*1e3, imag(Zpen)*1e3);
fprintf('|Z| = %5.1f mohm\n', abs(Zpen)*1e3);
fprintf(['structure               : R = %5.1f mohm, ' ...
    'wL = %5.1f mohm, '], ...
        real(Zstr)*1e3, imag(Zstr)*1e3);
fprintf('|Z| = %5.1f mohm\n', abs(Zstr)*1e3);
fprintf(['current in the structure: %4.0f %% of %3.0f ' ...
    'A = %4.0f A\n'], ...
        100*share, Iload, share*Iload);
fprintf('field at 1 m from it    : %5.1f uT\n', ...
        mu0*share*Iload/(2*pi*1)*1e6);

% ------------------------------------------- the result
% is not particular
Sv = [10 16 25 35 50 70 95]'*1e-6;
sh = zeros(numel(Sv), 3);
lens = [25 50 100];
for a = 1:numel(Sv)
    for b = 1:3
        Zp = rho_cu*lens(b)/Sv(a) + 1j*w*Lpu*lens(b);
        Zs = Rstr + 1j*w*0.4e-6*lens(b);
        sh(a, b) = 100*abs(Zp/(Zp + Zs));
    end
end

fprintf(['\nper cent of the neutral current in the ' ...
    'structure\n']);
fprintf('%10s %8s %8s %8s\n', 'S [mm2]', '25 m', ...
    '50 m', '100 m');
for a = 1:numel(Sv)
    fprintf('%10.0f %8.0f %8.0f %8.0f\n', Sv(a)*1e6, ...
        sh(a,1), sh(a,2), sh(a,3));
end

figure(1)
plot(Sv*1e6, sh(:,1), 'k-o', Sv*1e6, sh(:,2), 'k--s', ...
     Sv*1e6, sh(:,3), 'k:^');
grid on; axis([10 95 0 100])
xlabel('cross-section of the PEN conductor [mm$^2$]')
ylabel('neutral current in the structure [\%]')
legend('$25$ m', '$50$ m', '$100$ m', 'Location', ...
    'SouthEast')
save_fig(1, 'gnd_tnc_split', 16, 10);
