function Lp = partial_inductances(xs, ys, cs, r, f, ng)
%PARTIAL_INDUCTANCES  Partial inductance matrix of thin straight wires.
%
%   LP = PARTIAL_INDUCTANCES(XS,YS,CS,R) returns the static partial
%   inductances [H] of the straight segments (inductive cells) described
%   by
%
%     XS  (n x 2)  x coordinates of the start and end node of each
%                  segment, one segment per row: [x_start x_end] [m];
%     YS  (n x 2)  y coordinates, in the same way: [y_start y_end] [m];
%     CS  (n x 1)  conductor to which each segment belongs (1, 2, ...);
%     R            radius of the wires [m].
%
%   The segments lie in the x-y plane and may have any orientation; the
%   current of each segment flows from its start node to its end node.
%
%   LP = PARTIAL_INDUCTANCES(XS,YS,CS,R,F) includes the retardation at the
%   frequency F [Hz] (complex result); F = 0 gives the static matrix.
%   LP = PARTIAL_INDUCTANCES(XS,YS,CS,R,F,NG) uses NG Gauss-Legendre points
%   per segment (default 16, accuracy about 1e-5).
%
%   Lp(i,j) = mu0/(4 pi) (u_i . u_j) int_i int_j exp(-jkR)/R dl_i dl_j
%
%   with k = 2 pi F/c0. Two segments of the same conductor use the reduced
%   kernel R = sqrt(|r_i - r_j|^2 + R^2) (source on the axis, observation
%   point on the surface); segments of different conductors use the
%   distance between the axes. The singular part 1/R is integrated in
%   closed form along the source segment, the rest numerically.
%
%   Example: two parallel wires 1 m long, 5 mm apart, 10 segments each
%     x  = linspace(0, 1, 11).';
%     xs = [x(1:10) x(2:11); x(1:10) x(2:11)];
%     ys = [zeros(10,2); 5e-3*ones(10,2)];
%     cs = [ones(10,1); 2*ones(10,1)];
%     Lp = partial_inductances(xs, ys, cs, 0.5e-3);
%
%   Self-contained. See also POTENTIAL_COEFFICIENTS.

    if nargin < 5 || isempty(f),  f  = 0;  end
    if nargin < 6 || isempty(ng), ng = 16; end

    mu0 = 4*pi*1e-7;
    c0  = 299792458;
    k   = 2*pi*f/c0;
    [t, w] = gl_rule(ng);

    n  = size(xs, 1);
    Lp = zeros(n);
    for i = 1:n
        Si = [xs(i,1) ys(i,1); xs(i,2) ys(i,2)];
        ui = (Si(2,:) - Si(1,:))/norm(Si(2,:) - Si(1,:));
        for j = i:n
            Sj = [xs(j,1) ys(j,1); xs(j,2) ys(j,2)];
            uj = (Sj(2,:) - Sj(1,:))/norm(Sj(2,:) - Sj(1,:));
            a  = 0;
            if cs(i) == cs(j), a = r; end
            Lp(i,j) = mu0/(4*pi)*(ui*uj.')*seg_int(Si, Sj, a, k, t, w);
            Lp(j,i) = Lp(i,j);
        end
    end
end


function I = seg_int(Si, Sj, a, k, t, w)
%SEG_INT  int_i int_j exp(-jkR)/R, R = sqrt(|r_i - r_j|^2 + a^2).
%   1/R in closed form along segment j, numerically along segment i;
%   (exp(-jkR) - 1)/R, which is regular, numerically on both.
    s  = (t + 1)/2;
    Ai = Si(1,:);  Bi = Si(2,:);  Aj = Sj(1,:);  Bj = Sj(2,:);
    li = norm(Bi - Ai);  lj = norm(Bj - Aj);  uj = (Bj - Aj)/lj;
    p  = Ai + s*(Bi - Ai);   wp = w*li/2;     % points on segment i
    sa = (Aj - p)*uj.';      sb = (Bj - p)*uj.';
    rho = sqrt(max(sum((p - Aj).^2, 2) - sa.^2, 0) + a^2);
    I  = wp.'*(asinh(sb./rho) - asinh(sa./rho));
    if k ~= 0
        q = Aj + s*(Bj - Aj);  wq = w*lj/2;   % points on segment j
        R = sqrt((p(:,1) - q(:,1).').^2 + (p(:,2) - q(:,2).').^2 + a^2);
        G = -2i*sin(k*R/2).*exp(-1i*k*R/2)./R;   % (exp(-jkR) - 1)/R
        I = I + wp.'*G*wq;
    end
end


function [x, w] = gl_rule(n)
%GL_RULE  Gauss-Legendre nodes and weights on [-1, 1] (Golub-Welsch).
    m = 1:n-1;
    b = m./sqrt(4*m.^2 - 1);
    [V, D] = eig(diag(b, 1) + diag(b, -1));
    [x, idx] = sort(diag(D));
    w = 2*V(1, idx).'.^2;
end
