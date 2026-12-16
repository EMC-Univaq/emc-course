% lightning_induced_rusck.m
%
% Voltage induced on an overhead line by a nearby lightning stroke (chapter on
% the radiated susceptibility of lines, Exercise "overvoltage induced by a
% nearby stroke").
%
% The line is a single conductor at the height h over a perfectly conducting
% ground, infinitely long; the stroke hits the ground at the horizontal
% distance d from it, opposite the point x = 0.  The return stroke is the
% transmission-line model with a current step I0 travelling up at v = beta*c.
%
% For a line low compared with the distance of the stroke the scattered-
% voltage coupling equations, solved for an infinite line at x = 0, give
%
%   V(0,t) = -h d/dt Int_0^inf [ E_y/c + mu0 H_z ](x', 0, t - x'/c) dx'
%
% with E_y the vertical electric field and H_z the horizontal magnetic field
% across the line, both at the ground (rs_tl_step_fields.m).  The integrand is
% zero beyond x' = (c^2 t^2 - d^2)/(2 c t), where the field has not arrived.
%
% The script computes the peak of V(0,t) per ampere for beta = 0.3, 0.4, 0.5
% and d = 50 ... 500 m, compares it with Rusck's formula
%
%   Vmax = Z0 I0 h/d (1 + beta/sqrt(2)/sqrt(1 - beta^2/2)),  Z0 = 30 ohm,
%
% writes the waveforms for d = 50, 100, 200 m (lightning_induced_rusck.pgf),
% and computes, for a 20 kV line, the current that flashes the insulators over
% (1.5 CFO, IEEE Std 1410) and the current that exceeds the BIL of the
% transformers, with the probability that a stroke exceeds each,
% P(I >= Ix) = 1/(1 + (Ix/31)^2.6).
%
% Requires: rs_induced_V0.m, rs_tl_step_fields.m, gl_nodes.m, fig_style.m, save_fig.m
%
% Runs under Octave and Matlab (about a minute).

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here); addpath([here filesep '..' filesep 'common']);

c   = 299792458;
h   = 10;                         % height of the line [m]
I0  = 1;                          % step current [A]: results per ampere
nx  = 400;                        % nodes along the line
[xg, wg] = gl_nodes(nx);
s   = (xg + 1)/2;                 % nodes on [0,1], clustered towards the front
xx  = 1 - (1 - s).^2;  wx = wg/2 .* 2.*(1 - s);

Vfun = @(d, tt, beta) rs_induced_V0(d, tt, beta*c, h, I0, xx, wx);

% ---- comparison with Rusck ---------------------------------------------------
fprintf('%6s %6s %12s %10s %12s %8s\n', 'beta', 'd [m]', 'peak [V/A]', 't [us]', 'Rusck [V/A]', 'diff %');
for beta = [0.3 0.4 0.5]
    for d = [50 100 200 500]
        tt = d/c + linspace(0, max(3e-6, d/100*1.5e-6), 801);
        V  = Vfun(d, tt, beta);
        [Vm, k] = max(V);
        Vr = 30*I0*h/d*(1 + beta/sqrt(2)/sqrt(1 - beta^2/2));
        fprintf('%6.1f %6d %12.4f %10.3f %12.4f %8.2f\n', beta, d, Vm, 1e6*(tt(k)-d/c), Vr, 100*(Vm/Vr - 1));
    end
end

% ---- waveforms, beta = 0.4 -----------------------------------------------------
tau = [linspace(0, 1e-6, 101) linspace(1e-6, 6e-6, 101)];
tau(101) = [];
dd  = [50 100 200];  W = zeros(numel(dd), numel(tau));
for k = 1:numel(dd)
    W(k,:) = Vfun(dd(k), dd(k)/c + tau, 0.4);
end
try, fig_style(); catch, end
figure(1); clf;
plot(1e6*tau, W(1,:), 'k-'); hold on;
plot(1e6*tau, W(2,:), 'k--');
plot(1e6*tau, W(3,:), '-', 'Color', [0.5 0.5 0.5]);
grid on; xlim([0 6]); ylim([0 8.5]);
xlabel('time after the arrival of the front $[\mu\mathrm{s}]$');
ylabel('$V(0,t)/I_0\ [\mathrm{kV/kA}]$');
legend({'$d=50$ m', '$d=100$ m', '$d=200$ m'}, 'Location', 'northeast');
try, save_fig('lightning_induced_rusck'); catch, end
fid = fopen('lightning_induced_rusck.pgf', 'w');
for k = 1:numel(dd)
    fprintf(fid, '%% d = %d m\n\\addplot coordinates {(0,0) ', dd(k));
    fprintf(fid, '(%.3g,%.4g) ', [1e6*tau(2:4:end); W(k,2:4:end)]);
    fprintf(fid, '};\n');
end
fclose(fid);
fprintf('\nwaveforms written to lightning_induced_rusck.pgf\n\n');

% ---- the 20 kV line ------------------------------------------------------------
beta = 0.4;  k4 = 1 + beta/sqrt(2)/sqrt(1 - beta^2/2);
P    = @(Ix) 1./(1 + (Ix/31).^2.6);
fprintf('bracket of Rusck''s formula %.4f, Vmax d/I0 = %.1f kV m/kA\n', k4, 30*h*k4);
fprintf('%6s %14s %22s %22s %22s\n', 'd [m]', 'V(31 kA) [kV]', 'CFO 150 kV: Ic, P', 'CFO 300 kV: Ic, P', 'BIL 125 kV: I, P');
for d = [50 100 200 500]
    Ic1 = 1.5*150*d/(30*h*k4);  Ic2 = 1.5*300*d/(30*h*k4);  Ib = 125*d/(30*h*k4);
    fprintf('%6d %14.0f %14.1f %7.3f %14.1f %7.4f %14.1f %7.3f\n', d, 30*h*k4*31/d, ...
            Ic1, P(Ic1), Ic2, P(Ic2), Ib, P(Ib));
end

