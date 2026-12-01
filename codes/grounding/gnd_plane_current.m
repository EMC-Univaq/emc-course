% gnd_plane_current.m
%
% Where the return current of a trace flows on the plane
% beneath it (Chapter on grounding and bonding).
%
% Above the crossover frequency of gnd_return_split.m the
% return of a trace at a height h above a wide plane
% distributes itself as
%
%     J(x) = I/(pi*h) * 1/(1 + (x/h)^2)
%
% whose integral gives the fraction within a distance x of
% the trace,
%
%     I(x)/I = (2/pi)*atan(x/h)
%
% Half the current returns within +-h and eighty per cent
% within +-3h. A plane is therefore not a reservoir in
% which the current disperses: it is the second conductor
% of a transmission line, and it lies under the trace.
%
% Produces gnd_plane_current.png.
%
% Requires: fig_style.m, save_fig.m

clear;
close all
fig_style;

% dielectric thickness of an ordinary board
h = 0.2e-3;

fprintf(['\nfraction of the return current within +-x ' ...
    'of the trace\n']);
for k = [1 2 3 5 10 20]
    fprintf('   +-%2d h = %5.2f mm : %5.1f %%\n', ...
            k, k*h*1e3, 100*2/pi*atan(k));
end

x = linspace(-10, 10, 2001)';
J = 1./(1 + x.^2);
xc = linspace(0, 20, 500)';
cum = 2/pi*atan(xc)*100;

% width that carries a given fraction
for p = [0.5 0.8 0.9 0.99]
    fprintf(['   %4.0f %% of the return is within ' ...
        '+-%5.2f h = %5.2f mm\n'], ...
            100*p, tan(p*pi/2), tan(p*pi/2)*h*1e3);
end

figure(1)
subplot(2,1,1)
plot(x, J, 'k-'); hold on
plot([-3 -3], [0 1.08], 'k--', [3 3], [0 1.08], 'k--');
grid on; axis([-10 10 0 1.08])
xlabel('$x/h$'); ylabel('$J(x)/J(0)$')
subplot(2,1,2)
plot(xc, cum, 'k-'); hold on
plot([3 3], [0 79.5], 'k--', [0 3], [79.5 79.5], 'k--');
grid on; axis([0 20 0 100])
xlabel('$x/h$'); ylabel('current within $\pm x$ [\%]')
save_fig(1, 'gnd_plane_current', 16, 10);
