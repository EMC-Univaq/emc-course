function P = p_matrix_planar(xc, yc, zc, w, l, epsr, ground)
%P_MATRIX_PLANAR  Assemble the coefficient-of-potential matrix of a set
%                 of zero-thickness rectangular panels whose normals are
%                 parallel to z.
%
%   P = P_MATRIX_PLANAR(XC,YC,ZC,W,L) returns the dense, symmetric
%   N-by-N matrix P [1/F] such that v = P*q, where q collects the total
%   panel charges and v the average panel potentials. XC, YC, ZC are the
%   panel centres and W, L the panel sides along x and y (column vectors
%   of length N, or scalars if all panels are equal).
%
%   P = P_MATRIX_PLANAR(...,EPSR) uses a homogeneous medium of relative
%   permittivity EPSR (default 1).
%
%   P = P_MATRIX_PLANAR(...,EPSR,'ground') adds an infinite, grounded
%   PEC plane at z = 0 through image theory: each source panel is paired
%   with its mirror image of opposite charge at -ZC, so that the
%   potential vanishes on the plane. All panels must then have ZC > 0
%   and the ground plane needs no discretization.
%
%   Companion code for "Teaching Capacitance Extraction with PEEC",
%   submitted to IEEE Transactions on Education.

if nargin < 6 || isempty(epsr),  epsr  = 1;   end
if nargin < 7 || isempty(ground), ground = ''; end

xc = xc(:);  yc = yc(:);  zc = zc(:);
N  = numel(xc);
w  = w(:).*ones(N,1);
l  = l(:).*ones(N,1);

% (i,j) entries: panel i is the observation panel, panel j the source
Wi = w;      Li = l;          % column -> index i
Wj = w.';    Lj = l.';        % row    -> index j
dW = xc.' - xc;
dL = yc.' - yc;
dZ = zc.' - zc;

P = p_rect(Wi, Li, Wj, Lj, dW, dL, dZ, epsr);

if strcmpi(ground, 'ground')
    if any(zc <= 0)
        error('p_matrix_planar:ground', ...
              'With an image ground plane at z = 0 all panels must have zc > 0.');
    end
    % image of source panel j: same (x,y), height -zc(j), charge -q(j)
    dZi = -zc.' - zc;
    P   = P - p_rect(Wi, Li, Wj, Lj, dW, dL, dZi, epsr);
end

P = (P + P.')/2;              % enforce symmetry against round-off
end
