% tl_parameters.m
%
% Per-unit-length parameters, characteristic impedance and velocity of the
% two-conductor lines of the table of the chapter on two-conductor
% transmission lines: coaxial cable, two wires, wire above a plane,
% microstrip, stripline, overhead conductor and single-core power cable,
% and of the conductor 5 m above the ground of the exercise on the surge.
%
% In a homogeneous dielectric l*c = mu0*eps, so that the inductance alone
% defines the line: Zc = l*v and c = 1/(Zc*v). For the microstrip the
% effective permittivity and the characteristic impedance are those of
% Hammerstad, for the stripline the usual logarithmic approximation.
%
% The script also compares the exact inductance of the two-wire line, with
% the inverse hyperbolic cosine, with the logarithmic approximation that
% ignores the proximity effect.
%
% Produces no figure.

clear;
mu0 = 4*pi*1e-7;  eps0 = 8.854187817e-12;  v0 = 1/sqrt(mu0*eps0);

fprintf('\n%-34s %10s %10s %8s %7s\n', 'line', 'l [uH/m]', 'c [pF/m]', 'Zc [ohm]', 'v/v0');

% coaxial cable: a = 0.42 mm, b = 1.475 mm, polyethylene
a = 0.42e-3;  b = 1.475e-3;  er = 2.25;
l = mu0/(2*pi)*log(b/a);  c = 2*pi*eps0*er/log(b/a);
fprintf('%-34s %10.3f %10.1f %8.1f %7.3f\n', 'coaxial cable (reference)', ...
        l*1e6, c*1e12, sqrt(l/c), 1/sqrt(l*c)/v0);

% two wires in air: rw = 0.5 mm, d = 5 mm
rw = 0.5e-3;  d = 5e-3;
l = mu0/pi*acosh(d/(2*rw));  c = mu0*eps0/l;
fprintf('%-34s %10.3f %10.1f %8.1f %7.3f\n', 'two wires in air', ...
        l*1e6, c*1e12, sqrt(l/c), 1/sqrt(l*c)/v0);

% wire above a plane: rw = 0.5 mm, h = 10 mm
h = 10e-3;
l = mu0/(2*pi)*acosh(h/rw);  c = mu0*eps0/l;
fprintf('%-34s %10.3f %10.1f %8.1f %7.3f\n', 'wire above a plane', ...
        l*1e6, c*1e12, sqrt(l/c), 1/sqrt(l*c)/v0);

% microstrip on FR-4: w = 3 mm, h = 1.6 mm (Hammerstad, w/h >= 1)
er = 4.4;  w = 3e-3;  h = 1.6e-3;
eeff = (er + 1)/2 + (er - 1)/2/sqrt(1 + 12*h/w);
Zc = 120*pi/(sqrt(eeff)*(w/h + 1.393 + 0.667*log(w/h + 1.444)));
v = v0/sqrt(eeff);
fprintf('%-34s %10.3f %10.1f %8.1f %7.3f   (eps_eff = %.3f)\n', ...
        'microstrip on FR-4', Zc/v*1e6, 1/(Zc*v)*1e12, Zc, v/v0, eeff);

% stripline in FR-4: w = 0.5 mm, t = 35 um, b = 1.6 mm (w/b < 0.35)
w = 0.5e-3;  t = 35e-6;  b = 1.6e-3;
Zc = 60/sqrt(er)*log(4*b/(0.67*pi*(0.8*w + t)));
v = v0/sqrt(er);
fprintf('%-34s %10.3f %10.1f %8.1f %7.3f\n', 'stripline in FR-4', ...
        Zc/v*1e6, 1/(Zc*v)*1e12, Zc, v/v0);

% overhead conductor: rw = 1 cm, h = 10 m
rw = 1e-2;  h = 10;
l = mu0/(2*pi)*acosh(h/rw);  c = mu0*eps0/l;
fprintf('%-34s %10.3f %10.2f %8.1f %7.3f\n', 'overhead conductor, h = 10 m', ...
        l*1e6, c*1e12, sqrt(l/c), 1/sqrt(l*c)/v0);

% the conductor of the surge exercise: rw = 1 cm, h = 5 m
h = 5;
l = mu0/(2*pi)*log(2*h/rw);  c = mu0*eps0/l;
fprintf('%-34s %10.3f %10.2f %8.1f %7.3f\n', 'overhead conductor, h = 5 m', ...
        l*1e6, c*1e12, sqrt(l/c), 1/sqrt(l*c)/v0);

% single-core 20 kV cable, core to screen: a = 8 mm, b = 13.5 mm, XLPE
a = 8e-3;  b = 13.5e-3;  er = 2.3;
l = mu0/(2*pi)*log(b/a);  c = 2*pi*eps0*er/log(b/a);
fprintf('%-34s %10.3f %10.1f %8.1f %7.3f\n', 'single-core 20 kV cable', ...
        l*1e6, c*1e12, sqrt(l/c), 1/sqrt(l*c)/v0);

% two wires: logarithmic approximation against the exact expression
fprintf('\ntwo wires: error of ln(d/rw) with respect to acosh(d/(2 rw))\n');
for ratio = [2.5 3 4 5 10 20]
    fprintf('   d/rw = %4.1f : %+6.1f %%\n', ratio, ...
            100*(log(ratio)/acosh(ratio/2) - 1));
end
