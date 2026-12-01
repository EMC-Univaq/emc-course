% qp_detector.m
%
% Reading of the peak, quasi-peak and average detectors on a train of
% identical impulses, as a function of the repetition frequency (chapter on
% measuring instruments).
% The quasi-peak detector is modelled by the charge/discharge network
% prescribed by CISPR 16-1-1 for band B: the envelope at the output of the
% intermediate-frequency filter is a train of impulses of duration 1/B and
% the detector charges with the time constant tau_c and discharges with
% tau_d. The steady-state cycle is obtained in closed form and the reading
% is its mean value (the 160 ms critically damped meter
% reads it down to a few hertz; the reference remains the
% pulse-response curve of CISPR 16-1-1). For
% repetition frequencies above B the impulses overlap into a continuous
% envelope and all three detectors read the peak.
%
% Produces qp_detector_weighting.png (Fig. of the detectors) and prints the
% table of readings used in the exercise of the chapter.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

tau_c = 1e-3;              % charge time constant, band B
tau_d = 160e-3;            % discharge time constant, band B
B     = 9e3;               % measurement bandwidth, band B
Tp    = 1/B;               % duration of the impulse at the filter output

prf = logspace(0,4,400);   % pulse repetition frequency [Hz]
T   = 1./prf;              % repetition period

% steady state of the charge/discharge cycle
a = exp(-Tp/tau_c);        % attenuation of the charge over one impulse
b = exp(-(T-Tp)/tau_d);    % attenuation of the discharge between impulses
vmax = (1-a)./(1-a*b);     % value reached at the end of each impulse
vmin = vmax.*b;            % value left at the beginning of the next one

% mean value over one period = reading of the meter, normalized to the peak
mean_qp = (vmax*tau_d.*(1-b) + Tp - (1-vmin)*tau_c*(1-a))./T;
mean_qp(T <= Tp) = 1;      % overlapping impulses: continuous envelope

qp = 20*log10(mean_qp);    % quasi-peak, referred to the peak detector
av = 20*log10(min(Tp./T,1)); % average detector: the duty cycle, at most 1
pk = zeros(size(prf));     % peak detector: independent of the repetition

figure(1)
semilogx(prf,pk,'k-','LineWidth',1.2); hold on
semilogx(prf,qp,'k--','LineWidth',1.2);
semilogx(prf,av,'k-.','LineWidth',1.2);
grid on
axis([1 1e4 -60 5])
xlabel('pulse repetition frequency [Hz]')
ylabel('reading [dB]')
legend('peak','quasi-peak','average', ...
       'Location','SouthEast')
save_fig(1,'qp_detector_weighting',8.4,5.6);

% readings used in the exercise
for f = [10 100 1000]
    Tf = 1/f;
    bf = exp(-(Tf-Tp)/tau_d);
    vM = (1-a)/(1-a*bf);
    vm = vM*bf;
    m  = (vM*tau_d*(1-bf) + Tp - (1-vm)*tau_c*(1-a))/Tf;
    fprintf('PRF = %6.0f Hz: vmax = %.4f, vmin = %.4f, reading = %.4f (%.1f dB)\n', ...
            f, vM, vm, m, 20*log10(m));
end
