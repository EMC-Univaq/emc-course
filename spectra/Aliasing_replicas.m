% Aliasing_replicas.m
%
% Spectrum of a sampled signal: periodic repetition, with period omega_s, of a
% triangular baseband spectrum of half width omega_B. The three cases
% omega_s > 2 omega_B, omega_s = 2 omega_B and omega_s < 2 omega_B are compared,
% and in the last one the sum of the overlapping replicas is computed: where two
% linear tails overlap, their sum is the constant (1/Ts)(2 - omega_s/omega_B).
%
% Inclusion width in the notes: \linewidth (12,1 cm), hence a canvas of 16 cm.

clear
clc
close all
fig_style;

wB    = 1;                 % omega_B
H     = 1;                 % peak value, equal to 1/Ts
cases = [2.4 2.0 1.9/1.2]*wB;  % > 2 wB, = 2 wB, < 2 wB (the last
                               % is the ratio drawn in the notes)

for c = 1:length(cases)
   ws = cases(c);
   w  = linspace(-2.6*ws, 2.6*ws, 6000);
   Xs = zeros(size(w));
   for kk = -4:4
      t  = H*(1 - abs(w - kk*ws)/wB);
      Xs = Xs + t.*(t > 0);
   end
   figure
   plot(w, Xs)
   xlabel('$\omega$')
   ylabel('$X_s(\omega)$')
   grid on
   fprintf('omega_s/omega_B = %4.2f : max(Xs) = %6.4f, min over the band = %6.4f\n', ...
          ws/wB, max(Xs), min(Xs(abs(w) <= ws/2)));
   if ws < 2*wB
      fprintf('   overlap: the two tails add to %6.4f = (1/Ts)(2 - ws/wB)\n', ...
             H*(2 - ws/wB));
   end
end
save_fig('Aliasing3', 14.5, 6)
