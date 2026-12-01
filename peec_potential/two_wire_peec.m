function m = two_wire_peec(N, l, r, d)
%TWO_WIRE_PEEC  PEEC model of a two-wire line with N cells per wire.
%
%   M = TWO_WIRE_PEEC(N,L,R,D) builds the partial elements of two parallel
%   wires of length L, radius R and axes D apart, each cut into N cells.
%
%   Nodes: the N+1 ends of the cells of each wire, numbered along wire 1
%   (1 ... N+1) and then along wire 2 (N+2 ... 2N+2). Branches: the N cells
%   of wire 1 and then the N cells of wire 2, all directed along the axis.
%   The capacitive cell of a node is the stretch of wire around it, half an
%   inductive cell on each side (only one half at the ends of the wire):
%   the inductive and the capacitive cells are staggered by half a cell.
%
%   M is a structure with the fields
%     Lp   partial inductances, 2N x 2N [H]
%     P    coefficients of potential, (2N+2) x (2N+2) [1/F]
%     C    Maxwell matrix of the nodes, C = P^(-1) [F]
%     Cp   partial capacitances [F]: Cp(k,k) to infinity, Cp(i,j) between
%          nodes i and j
%     A    branch-node incidence matrix, 2N x (2N+2): +1 where the branch
%          current enters the node, -1 where it leaves it
%     in   the two nodes at the near end, [1, N+2]
%
%   Uses WIRE_INT. See also ZIN_MNA.

    eps0 = 8.8541878128e-12;
    mu0  = 4*pi*1e-7;

    z  = linspace(0, l, N+1);     % ends of the inductive cells
    h  = l/N;
    nb = 2*N;                     % branches
    nn = 2*(N+1);                 % nodes

    % inductive part: branch b lies on wire wb, between z(kb) and z(kb+1)
    wb = [ones(1,N) 2*ones(1,N)];
    kb = [1:N 1:N];
    Lp = zeros(nb);
    for a = 1:nb
        for b = 1:nb
            rho = d;
            if wb(a) == wb(b), rho = r; end
            Lp(a,b) = mu0/(4*pi)*wire_int(z(kb(a)), z(kb(a)+1), ...
                                          z(kb(b)), z(kb(b)+1), rho);
        end
    end

    % capacitive part: node n lies on wire wn at z(kn); its cell is
    % [z - h/2, z + h/2] clipped to the wire
    wn = [ones(1,N+1) 2*ones(1,N+1)];
    kn = [1:N+1 1:N+1];
    lo = max(0, z - h/2);
    hi = min(l, z + h/2);
    P  = zeros(nn);
    for i = 1:nn
        for j = 1:nn
            rho = d;
            if wn(i) == wn(j), rho = r; end
            li = hi(kn(i)) - lo(kn(i));
            lj = hi(kn(j)) - lo(kn(j));
            P(i,j) = wire_int(lo(kn(i)), hi(kn(i)), ...
                              lo(kn(j)), hi(kn(j)), rho)/(4*pi*eps0*li*lj);
        end
    end
    C  = P\eye(nn);
    C  = (C + C.')/2;
    Cp = -C;
    Cp(1:nn+1:end) = sum(C, 2);

    % incidence matrix: branch b goes from node (wb-1)(N+1)+kb to the next
    A = zeros(nb, nn);
    for b = 1:nb
        from = (wb(b)-1)*(N+1) + kb(b);
        A(b, from)   = -1;
        A(b, from+1) = +1;
    end

    m = struct('Lp', Lp, 'P', P, 'C', C, 'Cp', Cp, 'A', A, 'in', [1, N+2]);
end
