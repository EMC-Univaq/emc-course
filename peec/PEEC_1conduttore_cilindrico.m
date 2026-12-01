% PEEC_1conduttore_cilindrico.m
%
% Resistance and inductance of a cylindrical conductor versus frequency
% (exercise of the chapter on equivalent circuit models). The conductor is
% discretized into square elementary cells of side K*delta(fmax) and each
% cell is a branch with its resistance and self partial inductance, coupled
% to the others by the mutual partial inductances (volume-filament PEEC
% model). The numerical solution is compared with the rigorous one (Bessel
% functions) and with the asymptotic (low/high frequency) one.
% Produces the cross-section mesh, the 3D view and the plots of R and L.
%
% Requires: SkinEffectVFI_computation1.m, ExactMutualLp.m, LpSelfRect.m,
%           LpFilFil_complete.m, disegna_patches_ind.m

clear
close all

% global variables shared with the functions
global c0 mu0 eps0 z0 k0
global sigma

nf=100;
freq=logspace(1,7,nf);            % 10 Hz - 10 MHz
freqmax=max(freq);
c0=3e8;
mu0=4*pi*1e-7;
sigma=5.8e7;                      % conductivity of copper [S/m] (same value as in the chapter)
eps0=8.854187816997944e-12;
z0=sqrt(mu0/eps0);
lambda=c0./freq;                  % free-space wavelength
k0=0;                             % quasi-static assumption (k0 = omega/c0 neglected)

% Geometry: the cylinder is inscribed in a parallelepiped L x W x T
L=5e-3;                           % length [m]
W=500e-6;                         % width  [m]
T=500e-6;                         % thickness [m]
rw=W/2;                           % radius of the conductor [m]

% DC resistance of the whole conductor
R_DC=L/(sigma*pi*(rw)^2)*ones(1,nf);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Discretization
delta=1./sqrt(freq*pi*mu0*sigma); % skin depth
deltamin=1/sqrt(freqmax*pi*mu0*sigma); % minimum skin depth (at fmax)
K=0.5;                            % cell side as a fraction of deltamin (the larger K, the coarser)

% number of elementary cells along y and z (ceil: next integer above)
Nsy=ceil(W/(K*deltamin));
Nsz=ceil(T/(K*deltamin));

% size of each elementary cell
dycc=W/Nsy;
dzcc=T/Nsz;

% total number of cells of the square grid
Ns=Nsy*Nsz;

% centres of the cells over the cross section
yc=[dycc/2:dycc:W-dycc/2];
zc=[dzcc/2:dzcc:T-dzcc/2];
xc=0*L/2*ones(size(yc));

[Yc,Zc]=meshgrid(yc,zc);
Xc=0*L/2*ones(size(Yc));
rcc=[];                           % centres of the cells inside the circle
barra=[];                         % vertices of the elementary parallelepipeds (8 x 3 per cell)

% keep only the cells whose centre lies inside the circle of radius rw
for m=1:length(zc)
    for n=1:length(yc)
        d(m,n)=sqrt((Yc(m,n)-W/2)^2+(Zc(m,n)-T/2)^2);
        if d(m,n)<=W/2
            rcc=[rcc; Xc(m,n) Yc(m,n) Zc(m,n)];
            barra=[barra; Xc(m,n)-L/2 Yc(m,n)-dycc/2 Zc(m,n)-dzcc/2    Xc(m,n)+L/2 Yc(m,n)-dycc/2 Zc(m,n)-dzcc/2     Xc(m,n)-L/2 Yc(m,n)+dycc/2 Zc(m,n)-dzcc/2     Xc(m,n)+L/2 Yc(m,n)+dycc/2 Zc(m,n)-dzcc/2 ...
                Xc(m,n)-L/2 Yc(m,n)-dycc/2 Zc(m,n)+dzcc/2    Xc(m,n)+L/2 Yc(m,n)-dycc/2 Zc(m,n)+dzcc/2     Xc(m,n)-L/2 Yc(m,n)+dycc/2 Zc(m,n)+dzcc/2     Xc(m,n)+L/2 Yc(m,n)+dycc/2 Zc(m,n)+dzcc/2];
        end
    end
end

nbarre=size(barra,1);             % number of elementary conductors
xcc=rcc(:,1);
ycc=rcc(:,2);
zcc=rcc(:,3);

% cross section of the discretized conductor
figure
hold on
plot(rcc(:,2)*1e6,rcc(:,3)*1e6,'rx')
plot(rcc(:,2)*1e6,rcc(:,3)*1e6,'go')
axis equal
xlabel('$\mathrm{y\ [\mu m]}$','Interpreter','latex','fontsize',14)
ylabel('$\mathrm{z\ [\mu m]}$','Interpreter','latex','fontsize',14)
set(gca,'fontsize',14);
set(gca,'FontName','Times New Roman');
set(gca,'TickLabelInterpreter','latex');

% 3D view of the elementary volumes
figure
disegna_patches_ind(barra,ones(size(barra,1)));
axis equal
view(90,0)

% PEEC solution: R and L of the whole conductor versus frequency
[Rt,Lt]=SkinEffectVFI_computation1(barra,rcc,dycc,dzcc,freq,L,W,T,sigma*ones(1,length(freq)),Nsy,Nsz);

% Asymptotic solution (chapter on equivalent circuit models, Section "Models
% of conductors at high frequency")
r_LF=1/(sigma*pi*rw^2)*ones(nf,1);
r_HF=1./(sigma*2*pi*rw*delta).';
li_LF=mu0/(8*pi)*ones(1,nf);
li_HF=1/(4*pi*rw)*sqrt(mu0/(pi*sigma))./sqrt(freq);
R_LF=r_LF*L;
R_HF=r_HF*L;
Li_LF=li_LF*L;
Li_HF=li_HF*L;

Le=LpFilFil_complete(L,rw);       % external inductance (filament of length L at distance rw)
Lie_LF_t=Li_LF+Le;
Lie_HF_t=Li_HF+Le;

freq_switch=4/(sigma*pi*mu0*rw^2);   % intersection of the two asymptotes (rw/delta = 2)
for k=1:nf
    if freq(k)<freq_switch
        R_appr(k)=R_LF(k);
        L_appr(k)=Li_LF(k)+Le;
    else
        R_appr(k)=R_HF(k);
        L_appr(k)=Li_HF(k)+Le;
    end
end

% Rigorous solution: internal impedance per unit length with Bessel functions
omega=2*pi*freq;
mu=mu0;
k=1j*sqrt(1j*omega*mu*sigma);     % k = (1-j)/delta
J0=besselj(0,k*rw);
J1=besselj(1,k*rw);
Zpul=k./(2*pi*rw*sigma).*J0./J1;
Rpul=real(Zpul);
Lpul=imag(Zpul./omega);
Zrig=Zpul*L;
Rrig=Rpul*L;
Lrig=Lpul*L+Le;

% Plots
figure
loglog(freq,Rrig,'r',freq,squeeze(Rt(1,1,:)),'b--',freq,R_appr,'m-',freq,R_DC,'r-.','linewidth',2);
xlabel('$\mathrm{Frequency\ [Hz]}$','interpreter','latex','fontsize',14)
ylabel('$\mathrm{R\ [\Omega]}$','interpreter','latex','fontsize',14)
xlim([0 max(freq)])
legend({'R rigorous','R numerical (PEEC)','R asymptotic','R$_{\mathrm{DC}}$'},'interpreter','latex')
set(gca,'FontName','Times New Roman','fontsize',14);
set(gca,'TickLabelInterpreter','latex');

figure
loglog(freq,Lrig,'r',freq,squeeze(Lt(1,1,:)),'b--',freq,L_appr,'m-','linewidth',2);
xlabel('$\mathrm{Frequency\ [Hz]}$','interpreter','latex','fontsize',14)
ylabel('$\mathrm{L\ [H]}$','interpreter','latex','fontsize',14)
xlim([0 max(freq)])
legend({'L rigorous','L numerical (PEEC)','L asymptotic'},'interpreter','latex')
set(gca,'FontName','Times New Roman','fontsize',14);
set(gca,'TickLabelInterpreter','latex');
