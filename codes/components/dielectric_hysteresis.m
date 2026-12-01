% dielectric_hysteresis.m
%
% Polarization losses in a dielectric (Chapter 3, section on the loss tangent).
% The electric field and the electric displacement are
%
%     E(t) = E_M sin(w t),      D(t) = D_M sin(w t - theta)
%
% and the energy dissipated per cycle and per unit volume is the area of the
% loop they describe in the E-D plane. The script checks that the area
% computed from the curve itself (shoelace formula) is the closed form
% pi E_M D_M sin(theta) quoted in the caption of the figure, and prints the
% time lag theta/w between the two peaks, which the figure marks.
%
% The curves of the figure are drawn directly by pgfplots from
% sin(w t) and sin(w t - theta); this script provides the numbers.
%
% Runs under Octave and under Matlab.

clear
clc

f     = 2e6;             % frequency used in the figure
w     = 2*pi*f;
theta = [0, pi/10, pi/5];
nper  = 2;               % periods shown

fprintf('f = %.3g Hz, w = %.5g rad/s, %d periods = %.3g us\n\n', ...
       f, w, nper, nper/f*1e6);

phi = linspace(0, 2*pi, 200001);
for k = 1:numel(theta)
   th = theta(k);
   E  = sin(phi);
   D  = sin(phi - th);
   % shoelace formula on the closed curve (E,D)
   A  = 0.5*abs(sum(E(1:end-1).*D(2:end) - E(2:end).*D(1:end-1)));
   fprintf('theta = %.4f rad (%.1f deg):\n', th, th*180/pi);
   fprintf('   loop area, numerical  = %.6f\n', A);
   fprintf('   loop area, pi sin(th) = %.6f\n', pi*sin(th));
   fprintf(['   time lag theta/w      = %.4f us   (peak of E at %.4f us,' ...
           ' peak of D at %.4f us)\n\n'], ...
          th/w*1e6, (pi/2)/w*1e6, (pi/2+th)/w*1e6);
end

% loss tangent corresponding to the same phase shift: tan(delta) = tan(theta)
fprintf('tan(delta) = tan(theta): ');
fprintf('%.4f  ', tan(theta));
fprintf('\n');
