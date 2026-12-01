function [AE, AV, kx] = sources(f, th, ps, pol, E0, h, c0)
%SOURCES  Distributed sources impressed by a plane wave on a line above a plane.
%
%   [AE,AV,KX] = SOURCES(F,TH,PS,POL,E0,H,C0) returns the amplitudes of the
%   two distributed sources of the phase-voltage formulation for a
%   single-conductor line at the height H above a perfectly conducting
%   plane, illuminated at the frequency F by a plane wave of amplitude E0:
%
%       Es(x) = AE*exp(-j*KX*x)   [V/m]
%       Vi(x) = AV*exp(-j*KX*x)   [V],     Js(x) = Y'*Vi(x)
%
%   The incident field is the sum of the primary wave and of the wave
%   reflected by the plane. TH is the elevation and PS the azimuth of the
%   direction of incidence, in radians (TH = 0, PS = 0 is the wave grazing
%   the plane and travelling along the line); POL is 'V' for the vertical
%   polarization (TM) and 'H' for the horizontal one (TE); C0 is the speed
%   of light. KX is the wavenumber of the sources along the line.
%
%   Used by line_field_coupling.m.
%
%   See also TERMINALS, KERNEL.

    b = 2*pi*f/c0;  st = sin(th);
    if abs(st) < 1e-12
      g = h;                        % limit of sin(b h sin th)/(b sin th)
    else
      g = sin(b*h*st)/(b*st);
    end
    kx = b*cos(th)*cos(ps);
    if pol == 'V'
      AE =  1i*2*E0*cos(ps)*b*g;    AV = -2*E0*cos(th)*g;
    else
      AE = -1i*2*E0*sin(ps)*b*g*st; AV = 0;
    end
end
