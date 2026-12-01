function I = green_seg_int(Si, Sj, a, k, ng)
%GREEN_SEG_INT  Double integral of the Green's function over two straight
%               segments, with the singular part integrated analytically.
%
%   I = GREEN_SEG_INT(SI,SJ,A,K,NG) returns
%
%       int_{seg i} int_{seg j} exp(-j K R)/R  dl_i dl_j ,
%       R = sqrt(|r_i - r_j|^2 + A^2)
%
%   SI and SJ are 2x2 matrices with the end points of the two segments in
%   the xy plane, one per row: [x1 y1; x2 y2]. A is the reduced-kernel
%   offset: the wire radius when the two segments belong to the same wire
%   (the source on the axis, the observation point on the surface), zero
%   when they belong to different wires. K = omega/c0 is the wavenumber;
%   K = 0 gives the static (quasi-static PEEC) integral. NG is the number
%   of Gauss-Legendre points on each segment.
%
%   The Green's function is split as
%
%       exp(-jKR)/R = 1/R + (exp(-jKR) - 1)/R
%
%   The first term is singular, or nearly so, for cells that touch or
%   coincide: its integral along segment j is done in closed form,
%   asinh(sb/rho) - asinh(sa/rho), and only the integral along segment i
%   is numerical. The second term is regular (it tends to -jK for R -> 0)
%   and is integrated numerically on both segments.
%
%   Multiplied by mu0/(4 pi) and by the cosine of the angle between the
%   segments the integral is their partial inductance; divided by
%   4 pi eps0 l_i l_j it is their coefficient of potential.
%
%   Requires A > 0 for two segments that lie on the same straight line.
%   Uses GAUSS_LEGENDRE. See also PARTIAL_ELEMENTS_FW, WIRE_INT.

    [t, w] = gauss_legendre(ng);
    s  = (t + 1)/2;                       % Gauss points mapped to [0, 1]

    Ai = Si(1,:);  Bi = Si(2,:);
    Aj = Sj(1,:);  Bj = Sj(2,:);
    li = norm(Bi - Ai);
    lj = norm(Bj - Aj);
    uj = (Bj - Aj)/lj;                    % unit vector of segment j

    p  = Ai + s*(Bi - Ai);                % observation points, ng x 2
    wp = w*li/2;

    % static part: inner integral of 1/R along segment j in closed form
    sa  = (Aj - p)*uj.';                  % abscissae of the two ends of j
    sb  = (Bj - p)*uj.';                  % seen from each point p
    d2  = sum((p - Aj).^2, 2) - sa.^2;    % squared distance from line j
    rho = sqrt(max(d2, 0) + a^2);
    I   = wp.'*(asinh(sb./rho) - asinh(sa./rho));

    % dynamic part: regular, Gauss-Legendre on both segments
    if k ~= 0
        q  = Aj + s*(Bj - Aj);            % source points, ng x 2
        wq = w*lj/2;
        R  = sqrt((p(:,1) - q(:,1).').^2 + (p(:,2) - q(:,2).').^2 + a^2);
        G  = (exp(-1i*k*R) - 1)./R;
        G(k*R < 1e-8) = -1i*k;            % limit for R -> 0
        I  = I + wp.'*G*wq;
    end
end
