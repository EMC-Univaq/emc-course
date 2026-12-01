%% =======================================================================
%  Example 8 - Transient analysis of the two-wire line with the PEEC model
%
%  Chapter 8 of the notes, section "Transient response of the two-wire
%  line". The two wires of Examples 5-7 (r = 0.5 mm, d = 5 mm, l = 1 m,
%  copper) are driven at the near end by a real voltage source, vs(t) in
%  series with Rs = 20 ohm, and closed at the far end on RL = 30 ohm in
%  parallel with CL = 2 nF. Wire 1 lies on the x axis (nodes 1 ... nx+1),
%  wire 2 on the line y = d (nodes nx+2 ... 2nx+2); the + terminal of the
%  source is on wire 2. vs(t) is a double exponential of 1 kV peak:
%
%    slow pulse  1.2/50 us (tau1 = 68.22 us, tau2 = 0.405 us), ~200 us long
%    fast pulse  tau1 = 60 ns, tau2 = 0.4 ns: rise ~1 ns, ~200 ns long
%
%  For each pulse the number of cells per wire follows from the spectrum
%  of vs (cells of at most a tenth of the shortest significant wavelength)
%  and the MNA equations E dx/dt + K x = B vs (MNA_TWO_WIRE) are solved:
%
%   1. in the time domain, as a state-space system, with LSIM;
%   2. in the frequency domain, (s E + K) X = B Vs at every frequency of
%      the FFT of vs (FFT_UAq), and back to time with IFFT_UAq:
%        a. with the static partial elements (same model as LSIM),
%        b. with the retarded partial elements Lp(f), P(f);
%   3. as a reference, with the transmission line of Chapter 5 that has
%      the same L, C and resistance (exact chain matrix), through the
%      same FFT and IFFT.
%
%  Uses TWO_WIRE_GEOMETRY, PARTIAL_INDUCTANCES, POTENTIAL_COEFFICIENTS,
%  RETARDATION_INCREMENTS, MNA_TWO_WIRE, WIRE_INT, GAUSS_LEGENDRE, FFT_UAq,
%  IFFT_UAq, PAPERSTYLE, SAVE_FIG, and the Control System Toolbox (SS,
%  LSIM). Runtime: about two minutes, mostly the retarded solution of the
%  fast pulse. Figures saved in ./figures.
% ========================================================================
clear; close all; clc;
paperStyle();

if exist('fft_UAq', 'file') ~= 2 || exist('ifft_UAq', 'file') ~= 2
    error(['FFT_UAq and IFFT_UAq (Fourier transform and inverse ' ...
           'transform) must be on the MATLAB path.']);
end

mu0  = 4*pi*1e-7;
eps0 = 8.8541878128e-12;
c0   = 1/sqrt(mu0*eps0);

% line
l = 1;  r = 0.5e-3;  d = 5e-3;  sigma = 5.8e7;
% terminations
Rs = 20;  RL = 30;  CL = 2e-9;
% source
V0 = 1e3;

cases(1) = struct('name', 'slow', 'tau1', 68.22e-6, 'tau2', 0.4050e-6, ...
                  'T', 1e-3, 'N', 2^19, 'tu', 1e-6, 'tlab', '$t$ [$\mu$s]', ...
                  'tshow', 300e-6);
cases(2) = struct('name', 'fast', 'tau1', 60e-9, 'tau2', 0.4e-9, ...
                  'T', 2e-6, 'N', 2^16, 'tu', 1e-9, 'tlab', '$t$ [ns]', ...
                  'tshow', 300e-9);

% transmission line of the same two wires (Example 5): L, C, resistance
P11 = wire_int(0, l, 0, l, r)/(4*pi*eps0*l^2);
P12 = wire_int(0, l, 0, l, d)/(4*pi*eps0*l^2);
lpul = 2*mu0*eps0*l*(P11 - P12);          % [H/m]
cpul = 1/(2*l*(P11 - P12));               % [F/m]
rpul = 2/(sigma*pi*r^2);                  % [ohm/m], both wires

for c = 1:numel(cases)
    cs = cases(c);
    fprintf('\n===== %s pulse =====\n', cs.name);

    %% ---------------------------------------------------------------
    %  Source and its spectrum
    %  ---------------------------------------------------------------
    dt = cs.T/cs.N;
    t  = (0:cs.N-1)*dt;                   % row vector, as FFT_UAq wants
    tp = log(cs.tau1/cs.tau2)*cs.tau1*cs.tau2/(cs.tau1 - cs.tau2);
    pk = exp(-tp/cs.tau1) - exp(-tp/cs.tau2);
    vs = V0*(exp(-t/cs.tau1) - exp(-t/cs.tau2))/pk;

    Tr = fft_UAq(t, vs);
    f  = Tr(1,:);
    Vs = Tr(2,:);

    %% ---------------------------------------------------------------
    %  Number of cells from the spectrum: h <= lambda_min/10
    %  ---------------------------------------------------------------
    fmax = f(find(abs(Vs) >= 1e-3*max(abs(Vs)), 1, 'last'));
    nx   = max(10, ceil(10*l*fmax/c0));
    fprintf('spectrum down to 1e-3 at %.3g MHz: nx = %d cells per wire\n', ...
            fmax/1e6, nx);

    %% ---------------------------------------------------------------
    %  Static partial elements and MNA matrices
    %  ---------------------------------------------------------------
    [xl, yl, cl, xc, yc, cc] = two_wire_geometry(nx, l, d);
    Lp0 = partial_inductances(xl, yl, cl, r);       % static, [H]
    P0  = potential_coefficients(xc, yc, cc, r);    % static, [1/F]
    Rcell = (l/nx)/(sigma*pi*r^2);
    M0 = mna_two_wire(nx, Lp0, P0, Rcell, Rs, RL, CL);
    fprintf('MNA unknowns: %d node potentials, %d branch currents\n', ...
            size(M0.E,1) - 2*nx, 2*nx);

    %% ---------------------------------------------------------------
    %  1. Time domain: state equations and LSIM
    %  ---------------------------------------------------------------
    tic;
    sys    = ss(-M0.E\M0.K, M0.E\M0.B, M0.Cout, M0.Dout);
    y_lsim = lsim(sys, vs(:), t(:)).';    % 3 x N: v_in, v_load, i_s
    fprintf('LSIM: %.1f s\n', toc);

    %% ---------------------------------------------------------------
    %  2a. Frequency domain, static partial elements
    %  ---------------------------------------------------------------
    tic;
    fs    = f;
    fs(1) = f(2)/10;    % at f = 0 the potentials of an isolated pair are
                        % undefined: a very low frequency stands for DC
    H0 = zeros(3, numel(f));
    for k = 1:numel(f)
        s = 2i*pi*fs(k);
        H0(:,k) = M0.Cout*((s*M0.E + M0.K)\M0.B) + M0.Dout;
    end
    fprintf('frequency domain, static: %d frequencies, %.1f s\n', ...
            numel(f), toc);

    %% ---------------------------------------------------------------
    %  2b. Frequency domain, retarded partial elements (up to the
    %      frequency where the spectrum is 1e-4 of its peak; above it the
    %      static solution is kept)
    %  ---------------------------------------------------------------
    tic;
    fcut = f(find(abs(Vs) >= 1e-4*max(abs(Vs)), 1, 'last'));
    kcut = find(f <= fcut, 1, 'last');
    H1   = H0;
    for k = 1:kcut
        [dLp, dP] = retardation_increments(xl, yl, cl, xc, yc, cc, r, ...
                                           fs(k), 6);
        M1 = mna_two_wire(nx, Lp0 + dLp, P0 + dP, Rcell, Rs, RL, CL);
        s  = 2i*pi*fs(k);
        H1(:,k) = M1.Cout*((s*M1.E + M1.K)\M1.B) + M1.Dout;
    end
    fprintf(['frequency domain, retarded up to %.3g MHz: ' ...
             '%d frequencies, %.1f s\n'], ...
            fcut/1e6, kcut, toc);

    % check of the fast 6-point integration of the retarded part at fcut
    [dLp, dP] = retardation_increments(xl, yl, cl, xc, yc, cc, r, fcut, 6);
    Lpf = partial_inductances(xl, yl, cl, r, fcut);
    Pf  = potential_coefficients(xc, yc, cc, r, fcut);
    fprintf(['retarded elements at %.3g MHz, 6 points against ' ...
             'PARTIAL_INDUCTANCES, 16 points: ' ...
             '%.1e (Lp), %.1e (P) of the largest element\n'], fcut/1e6, ...
            max(abs(Lp0(:) + dLp(:) - Lpf(:)))/max(abs(Lp0(:))), ...
            max(abs(P0(:) + dP(:) - Pf(:)))/max(abs(P0(:))));

    %% ---------------------------------------------------------------
    %  3. Transmission line with the same l, c, r (chain matrix)
    %  ---------------------------------------------------------------
    w   = 2*pi*fs;
    Z   = rpul + 1i*w*lpul;
    Y   = 1i*w*cpul;
    gam = sqrt(Z.*Y);
    Zc  = sqrt(Z./Y);
    ZL  = RL./(1 + 1i*w*RL*CL);           % RL in parallel with CL
    ch  = cosh(gam*l);
    sh  = sinh(gam*l);
    I2  = 1./((ch.*ZL + Zc.*sh) + Rs*(sh./Zc.*ZL + ch));  % load current
    V1  = (ch.*ZL + Zc.*sh).*I2;                         % v_in
    I1  = (sh./Zc.*ZL + ch).*I2;                          % i_s
    HT  = [V1; ZL.*I2; I1];

    %% ---------------------------------------------------------------
    %  Back to the time domain with IFFT_UAq
    %  ---------------------------------------------------------------
    [tb, y0] = to_time(f, H0.*Vs);
    [~,  y1] = to_time(f, H1.*Vs);
    [~,  yT] = to_time(f, HT.*Vs);

    names = {'v_in [V]', 'v_load [V]', 'i_s [A]'};
    fprintf('%-11s %10s %10s %12s %12s %12s\n', '', 'peak', 'at [s]', ...
            '|LSIM-FFT|', '|ret-stat|', '|line-PEEC|');
    for i = 1:3
        [pv, ip] = max(abs(y0(i,:)));
        yl0 = interp1(tb, y0(i,:), t, 'linear', 'extrap');
        fprintf('%-11s %10.4g %10.3g %12.2e %12.2e %12.2e\n', names{i}, ...
                y0(i,ip), tb(ip), max(abs(y_lsim(i,:) - yl0))/pv, ...
                max(abs(y1(i,:) - y0(i,:)))/pv, ...
                max(abs(yT(i,:) - y0(i,:)))/pv);
    end
    fprintf('(differences relative to the peak of the static FFT solution)\n');

    %% ---------------------------------------------------------------
    %  Figures
    %  ---------------------------------------------------------------
    fig = figure('Units', 'centimeters', 'Position', [2 2 16 20]);
    ylab = {'$v_{in}$ [V]', '$v_{load}$ [V]', '$i_s$ [A]'};
    for i = 1:3
        subplot(3, 1, i);
        if i < 3
            plot(t/cs.tu, vs, 'k:');  hold on;
        end
        plot(t/cs.tu,  y_lsim(i,:), '-');  hold on;
        plot(tb/cs.tu, y0(i,:), '--');
        plot(tb/cs.tu, y1(i,:), '-.');
        plot(tb/cs.tu, yT(i,:), ':');
        xlim([0 cs.tshow/cs.tu]);  grid on;
        ylabel(ylab{i});
    end
    xlabel(cs.tlab);
    subplot(3, 1, 2);  xlabel(cs.tlab);
    subplot(3, 1, 1);
    legend('$v_s$', 'LSIM', 'FFT, static', 'FFT, retarded', ...
           'transmission line', 'Location', 'northeast');
    save_fig(fig, ['two_wire_transient_' cs.name]);
end


function [tb, y] = to_time(f, Y)
%TO_TIME  Inverse transform, one row of Y at a time, with IFFT_UAq.
    for i = size(Y, 1):-1:1
        At = ifft_UAq(f, Y(i,:), 0, '');
        y(i,:) = At(2,:);
    end
    tb = At(1,:);
end
