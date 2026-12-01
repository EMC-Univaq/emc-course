function [Rt,Lt]=SkinEffectVFI_computation1(barra,rcc,dycc,dzcc,freq,Length,Width,Thickness,sigma,Nsy,Nsz)
%SKINEFFECTVFI_COMPUTATION1  Resistance and inductance of a conductor
%   discretized into parallel elementary filaments (volume-filament PEEC).
%
%   barra   vertices of the elementary parallelepipeds, one row per cell
%   rcc     centres of the cells
%   dycc, dzcc   cell sizes across the current
%   freq    frequency vector; sigma(k) conductivity at each frequency
%   Length  length of the cells (all cells carry current along x)
%
%   Each cell is a branch with resistance R_i and self partial inductance
%   L_pii, coupled to the others by the mutual partial inductances L_pik.
%   All branches are in parallel between the two end faces: with a unit
%   voltage the currents are I = Z\1, the total admittance is the sum of the
%   entries of Z^{-1} and Z_t = 1/Y_t; Rt = Re(Z_t), Lt = Im(Z_t)/omega.
%
%   Requires: LpSelfRect.m, ExactMutualLp.m

global k0
k0=0;

w=2*pi*freq;
s=1j*w;
nbarre=size(barra,1);
R=zeros(nbarre,nbarre,length(freq));
for k=1:length(freq)
    R(:,:,k)=Length./sigma(k)./(dycc.*dzcc)*eye(nbarre); % resistance of each cell
end

% Partial inductance matrix (symmetric: only the lower triangle is computed)
for n=1:nbarre
    n
    for m=n:nbarre
        if m==n
            Lp_st(m,n)=LpSelfRect(Length,dycc,dzcc);       % self partial inductance
        else
            unit_vector1=[1 0 0];                          % current directions
            unit_vector2=[1 0 0];
            Rcc=norm(rcc(m,:)-rcc(n,:),2);
            Lp_st(m,n)=ExactMutualLp(barra(m,:),barra(n,:),unit_vector1,unit_vector2).*exp(-1j*k0*Rcc);
        end
        Lp_st(n,m)=Lp_st(m,n);
    end
end

% Unit voltage applied to all the cells (they are in parallel)
Vs=[ones(size(R,1),1)];

for k=1:length(freq)
    Z(:,:,k)=R(:,:,k)+s(k)*Lp_st;
    Y(:,:,k)=Z(:,:,k)\eye(size(Z,1));
    I(:,k)=Z(:,:,k)\Vs;               % currents of the cells at frequency k
end
dy=Width/Nsy;
dz=Thickness/Nsz;

% Impedance of the whole conductor, including the skin effect
for k=1:length(freq)
    Y11=Y(:,:,k);
    Y11t=sum(sum(Y11));
    Yt=[Y11t];
    Zt(:,:,k)=inv(Yt);
    Rt(:,:,k)=real(Zt(:,:,k));
    Lt(:,:,k)=imag(Zt(:,:,k))./w(k);  % reactance divided by the angular frequency
end

nf=length(freq);
