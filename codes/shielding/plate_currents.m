function Ii = plate_currents(Zs, N, wp, ys, xk, yk, Ik, f)
%PLATE_CURRENTS  Currents induced in a thin flat plate by line currents.
%
%   II = PLATE_CURRENTS(ZS,N,WP,YS,XK,YK,IK,F) returns the phasors of the
%   currents [A] induced at the frequency F in the N strips of equal width
%   into which a thin plate of width WP, infinitely long and lying at the
%   height YS, is divided; the plate has the surface impedance ZS
%   [ohm/square] and the sources are the filaments at (XK,YK) carrying the
%   current phasors IK.
%
%   The integral equation
%
%       ZS*J(x) + j*w*[ A_src(x) - mu0/(2*pi) Int J(x') ln|x-x'| dx' + C ] = 0
%
%   is collocated at the centres of the strips, the self term of the
%   logarithmic kernel being its mean over a strip, ln(dx) - 3/2. The
%   constant C is the extra unknown that goes with the constraint of zero
%   net current: the plate is isolated.
%
%   Used by open_shield_flat_line.m.
%
%   See also BFILAMENTS, BFILC.

    mu0 = 4*pi*1e-7;  w = 2*pi*f;
    dx = wp/N;  xc = (-wp/2 + dx/2) + dx*(0:N-1);
    D  = abs(bsxfun(@minus, xc(:), xc(:).'));
    Lg = log(D + eye(N));                       % ln|xi-xj|, diagonal put to 0
    Lg(logical(eye(N))) = log(dx) - 1.5;        % mean of ln over the strip
    M  = -mu0/(2*pi)*Lg;                        % A_ind_i = sum_j M_ij * I_j
    As = zeros(N,1);
    for k = 1:numel(Ik)
      As = As - mu0*Ik(k)/(2*pi)*log(hypot(xc(:)-xk(k), ys-yk(k)));
    end
    % unknowns [I_1..I_N ; Phi],  I_j = J_j*dx  [A]
    A = zeros(N+1,N+1);  b = zeros(N+1,1);
    A(1:N,1:N) = Zs/dx*eye(N) + 1i*w*M;
    A(1:N,N+1) = 1;
    A(N+1,1:N) = 1;
    b(1:N)     = -1i*w*As;
    x = A\b;  Ii = x(1:N);
end
