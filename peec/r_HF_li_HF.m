% r_HF_li_HF.m
%
% Asymptotic plots of the resistance and internal inductance per unit length
% of a round copper wire (r_w = 6 mil) versus frequency: DC and high-frequency
% asymptotes, their sum r_DC + r_HF and the piecewise approximation switching
% at r_w/delta = 2 (chapter on equivalent circuit models, Fig. R_Li_effetto_pelle).

clear
close all

mu0=4*pi*1e-7;
gamma=5.8e7;
rw=6*2.54e-5;
f=logspace(0,9,2000);
nf=length(f);

delta=1./sqrt(gamma*pi*f*mu0);
r_LF=1/(gamma*pi*rw^2)*ones(nf,1);
r_HF=1./(gamma*2*pi*rw*delta).';
r_t=r_LF+r_HF;
li_LF=mu0/(8*pi)*ones(nf,1);
li_HF=1/(4*pi*rw)*sqrt(mu0/(pi*gamma))./sqrt(f);

fdelta=4/(gamma*pi*mu0*rw^2); % condition rw/delta = 2
idx=find(f<=fdelta);
r=zeros(nf,1);
r(idx)=r_LF(idx);
li(idx)=li_LF(idx);
idx=find(f>=fdelta);
r(idx)=r_HF(idx);
li(idx)=li_HF(idx);

figure
loglog(f,r_LF,'r',f,abs(r_HF),'b--',f,r_t,'m-.','linewidth',2)
xlabel('Frequency [Hz]','Interpreter','latex','fontsize',14)
ylabel('$r$ [$\Omega$/m]','Interpreter','latex','fontsize',14)
set(gca,'fontsize',14);
set(gca,'TickLabelInterpreter','latex');
legend({'$r_{\mathrm{DC}}$','$r_{\mathrm{HF}}$','$r_t$'},'Interpreter','latex')
xlim([0 1e9])

figure
loglog(f,li_LF,'r',f,li,'b--','linewidth',2)
xlabel('Frequency [Hz]','Interpreter','latex','fontsize',14)
ylabel('$l_{i,\mathrm{HF}}$ [H/m]','Interpreter','latex','fontsize',14)
set(gca,'fontsize',14);
set(gca,'TickLabelInterpreter','latex');
xlim([0 1e9])
legend({'$l_{i,\mathrm{DC}}$','$l_{i,\mathrm{HF}}$'},'Interpreter','latex')

