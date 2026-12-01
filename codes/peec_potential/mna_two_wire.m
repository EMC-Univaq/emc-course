function M = mna_two_wire(nx, Lp, P, Rcell, Rs, RL, CL)
%MNA_TWO_WIRE  MNA equations of the PEEC model of a two-wire line driven
%              by a real voltage source and closed on a parallel RC load.
%
%   M = MNA_TWO_WIRE(NX,LP,P,RCELL,RS,RL,CL) assembles, for the cells of
%   TWO_WIRE_GEOMETRY with NX cells per wire (wire 1 on the x axis, nodes
%   1 ... NX+1; wire 2 on the line y = d, nodes NX+2 ... 2NX+2),
%
%       E dx/dt + K x = B vs(t)          (time domain)
%       (s E + K) X   = B Vs(s)          (frequency domain)
%
%   with x = [V; I]: V the node potentials (referred to infinity), I the
%   branch currents. The two block rows are the equations of the MNA in
%   the notes,
%
%       KCL:  (C + C_L) dV/dt + G V - A.' I = b vs / Rs
%       KVL:  A V + R I + Lp dI/dt = 0
%
%   C = P^(-1) is the Maxwell matrix of the PEEC nodes. The circuit:
%     - near end: ideal source vs in series with RS, between node 1
%       (wire 1, -) and node NX+2 (wire 2, +), written as its Norton
%       equivalent: conductance 1/RS and current vs/RS into node NX+2;
%     - far end: RL in parallel with CL between node NX+1 (wire 1) and
%       node 2NX+2 (wire 2).
%   LP and P may be complex (retarded partial elements at one frequency).
%   RCELL is the resistance of one inductive cell.
%
%   M is a structure with the fields E, K, B, and the output equation
%   y = Cout x + Dout vs, with the rows
%       v_in   = V(NX+2)  - V(1)          voltage at the near end
%       v_load = V(2NX+2) - V(NX+1)       voltage across the load
%       i_s    = (vs - v_in)/RS           current delivered by the source
%   and the node numbers n1, n3 (near end), nR, n4 (far end).

    nb = 2*nx;               % branches
    nn = 2*nx + 2;           % nodes
    n1 = 1;       n3 = nx + 2;          % near end: wire 1, wire 2
    nR = nx + 1;  n4 = 2*nx + 2;        % far end:  wire 1, wire 2

    % incidence matrix: +1 where the branch current enters the node
    A = zeros(nb, nn);
    for b = 1:nb
        w = ceil(b/nx);                 % wire of branch b
        m = b - (w - 1)*nx;             % position along the wire
        from = (w - 1)*(nx + 1) + m;
        A(b, from)     = -1;
        A(b, from + 1) = +1;
    end

    % capacitances: PEEC nodes, plus the load capacitor (nR - n4)
    Ce = P\eye(nn);
    Ce([nR n4], [nR n4]) = Ce([nR n4], [nR n4]) + CL*[1 -1; -1 1];

    % conductances: source resistance (n1 - n3), load resistance (nR - n4)
    G = zeros(nn);
    G([n1 n3], [n1 n3]) = G([n1 n3], [n1 n3]) + [1 -1; -1 1]/Rs;
    G([nR n4], [nR n4]) = G([nR n4], [nR n4]) + [1 -1; -1 1]/RL;

    % Norton current of the source: into node n3 (+), out of node n1 (-)
    bV = zeros(nn, 1);
    bV(n3) =  1/Rs;
    bV(n1) = -1/Rs;

    M.E = [Ce, zeros(nn, nb); zeros(nb, nn), Lp];
    M.K = [G, -A.'; A, Rcell*eye(nb)];
    M.B = [bV; zeros(nb, 1)];

    % outputs: input voltage, load voltage, source current
    M.Cout = zeros(3, nn + nb);
    M.Cout(1, [n3 n1]) = [1 -1];
    M.Cout(2, [n4 nR]) = [1 -1];
    M.Cout(3, [n3 n1]) = [-1 1]/Rs;
    M.Dout = [0; 0; 1/Rs];

    M.n1 = n1;  M.n3 = n3;  M.nR = nR;  M.n4 = n4;
end
