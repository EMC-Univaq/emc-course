% power_line_fields.m
% Electric field and magnetic flux density at 1 m above
% ground under a 380 kV line with the three phases in a
% horizontal plane (Fig. fig:DAmore_168ab).
%
% Electric field: the ground is a perfect conductor at
% 50 Hz, each phase has an image of opposite charge at
% -y_i. The charges per unit length follow from the
% phase voltages through the matrix of the potential
% coefficients, Q = P^-1 V, with
%   P_ii = ln(2 y_i / r_e) / (2 pi eps0)
%   P_ij = ln(D'_ij / D_ij) / (2 pi eps0)
% Magnetic field: the images lie a penetration depth
% below the ground (about 1 km) and are neglected.
% The guard wires are neglected in both calculations.
% All values are r.m.s.; the resultant is
% sqrt(|Ex|^2 + |Ey|^2), and likewise for B.
%
% Written for MATLAB; it also runs under GNU Octave.
% The figures use the LaTeX interpreter.

clear; close all;

eps0 = 8.854187817e-12;      % permittivity [F/m]
mu0  = 4*pi*1e-7;            % permeability [H/m]

% ---------------- data
xc = [-7.4 0 7.4];           % phase positions [m]
yc = [11 11 11];             % heights, mid-span [m]
re = 0.147;                  % equivalent radius [m]
Vll = 380e3;                 % line-to-line voltage
Irms = 1500;                 % phase current [A]
yP = 1;                      % height of the profile
x = -50:0.1:50;              % transverse coordinate

a = exp(-1j*2*pi/3);         % phase rotation
V = Vll/sqrt(3)*[1 a a^2].'; % phase voltages [V]
I = Irms*[1 a a^2].';        % phase currents [A]

% ---------------- potential coefficients
n = numel(xc);
P = zeros(n);
for i = 1:n
  for k = 1:n
    if i == k
      P(i,k) = log(2*yc(i)/re);
    else
      Dik = hypot(xc(i)-xc(k), yc(i)-yc(k));
      Dpk = hypot(xc(i)-xc(k), yc(i)+yc(k));
      P(i,k) = log(Dpk/Dik);
    end
  end
end
P = P/(2*pi*eps0);
Q = P\V;                     % charges [C/m]

% ---------------- fields along the profile
Ex = zeros(size(x)); Ey = Ex; Bx = Ex; By = Ex;
for i = 1:n
  dx = x - xc(i);
  D2  = dx.^2 + (yP - yc(i))^2;   % to the phase
  Dp2 = dx.^2 + (yP + yc(i))^2;   % to its image
  k = Q(i)/(2*pi*eps0);
  Ex = Ex + k*(dx./D2 - dx./Dp2);
  Ey = Ey + k*((yP-yc(i))./D2 - (yP+yc(i))./Dp2);
  Bx = Bx - mu0/(2*pi)*(yP-yc(i))./D2*I(i);
  By = By + mu0/(2*pi)*dx./D2*I(i);
end
E = sqrt(abs(Ex).^2 + abs(Ey).^2)/1e3;   % [kV/m]
B = sqrt(abs(Bx).^2 + abs(By).^2)*1e6;   % [uT]

% ---------------- numbers quoted in the text
[Em, iE] = max(E);
[Bm, iB] = max(B);
i0  = find(abs(x) < 1e-9);
i25 = find(abs(x-25) < 1e-9);
fprintf('E max %.2f kV/m at x = %.1f m\n', Em, x(iE));
fprintf('E on the axis %.2f kV/m\n', E(i0));
fprintf('E at 25 m %.2f kV/m\n', E(i25));
fprintf('B max %.1f uT at x = %.1f m\n', Bm, x(iB));
fprintf('B at 25 m %.2f uT\n', B(i25));

% ---------------- figures
figure;
subplot(1,2,1);
plot(x, E, 'k', 'LineWidth', 1.2); grid on;
xlabel('$x$ [m]', 'Interpreter', 'latex');
ylabel('$E$ [kV/m]', 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex');
subplot(1,2,2);
plot(x, B, 'k', 'LineWidth', 1.2); grid on;
xlabel('$x$ [m]', 'Interpreter', 'latex');
ylabel('$B$ [$\mu$T]', 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex');
