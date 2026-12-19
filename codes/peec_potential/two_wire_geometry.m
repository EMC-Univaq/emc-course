function [xl, yl, cl, xc, yc, cc] = two_wire_geometry(nx, l, d)
%TWO_WIRE_GEOMETRY  Cells of a two-wire line for the PEEC model.
%
%   [XL,YL,CL,XC,YC,CC] = TWO_WIRE_GEOMETRY(NX,L,D) cuts two parallel wires
%   of length L into NX inductive cells each. The origin of the x-y
%   reference is the left end of wire 1, which lies on the x axis; wire 2
%   lies on the line y = D.
%
%   XL, YL  (2NX x 2) x and y of the left and right ends of each inductive
%           cell, one cell per row, the cells of wire 1 first;
%   CL      (2NX x 1) wire to which each inductive cell belongs;
%   XC, YC  (2(NX+1) x 2) the same for the capacitive cells, centered on
%           the nodes (half cells at the two ends);
%   CC      (2(NX+1) x 1) wire of each capacitive cell.
%
%   Node k of wire 1 is x = (k-1) L/NX, k = 1 ... NX+1; the nodes of wire 2
%   follow, NX+2 ... 2NX+2. Inductive cell m of wire 1 goes from node m to
%   node m+1. This is the construction of example7_two_wire_retarded.m.

    h  = l/nx;
    x1 = linspace(0, l, nx+1).';   y1 = zeros(nx+1, 1);
    x2 = x1;                       y2 = d*ones(nx+1, 1);

    xl1 = [x1(1:nx) x1(2:nx+1)];   yl1 = [y1(1:nx) y1(2:nx+1)];
    xl2 = [x2(1:nx) x2(2:nx+1)];   yl2 = [y2(1:nx) y2(2:nx+1)];
    xl  = [xl1; xl2];              yl  = [yl1; yl2];
    cl  = [ones(nx,1); 2*ones(nx,1)];

    xc1 = [max(x1 - h/2, 0) min(x1 + h/2, l)];   yc1 = [y1 y1];
    xc2 = [max(x2 - h/2, 0) min(x2 + h/2, l)];   yc2 = [y2 y2];
    xc  = [xc1; xc2];              yc  = [yc1; yc2];
    cc  = [ones(nx+1,1); 2*ones(nx+1,1)];
end
