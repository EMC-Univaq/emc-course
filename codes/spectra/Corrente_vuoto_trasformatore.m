% Corrente_vuoto_trasformatore.m
%
% Magnetizing (no-load) current of a transformer with a saturable core
% (Chapter 4, example of a waveform with half-wave symmetry). The B-H
% characteristic is obtained by integrating the differential permeability
% dmul.m; the flux is then integrated in time from a sinusoidal voltage and
% the current follows from the characteristic.
% Produces Corrente_vuoto_trasformatore.png.
%
% Requires: dmul.m, fig_style.m, save_fig.m

clear;
close all
fig_style;

hd=linspace(1,1000,300);

dh=(max(hd)-min(hd))/length(hd);
hmin=min(hd);

for k=1:length(hd), 
      bd(k)=quad('dmul',hmin,hd(k));
end;
hs=-fliplr(hd);
bs=-fliplr(bd);
b=[bs setdiff(bd,0)];
h=[hs setdiff(hd,hd(1))];
figure
plot(h,b,'linewidth',2);
xlabel('$H\ [\mathrm{A/m}]$');
ylabel('$B\ [\mathrm{T}]$');

% Absolute permeability
mu=b./h;
figure
plot(h,mu,'linewidth',2);
xlabel('$H\ [\mathrm{A/m}]$');
ylabel('$\mu_{\mathrm{ass}}\ [\mathrm{H/m}]$');

% Incremental permeability
dmuinc=diff(b)./(dh);
figure
plot(h(1:end-1),dmuinc,'linewidth',2);
xlabel('$H\ [\mathrm{A/m}]$');
ylabel('$\mu_{\mathrm{inc}}\ [\mathrm{H/m}]$');

% Differential permeability
dmu=dmul(h);
figure
plot(h,dmu,'linewidth',2);
xlabel('$H\ [\mathrm{A/m}]$');
ylabel('$\mu_{\mathrm{diff}}\ [\mathrm{H/m}]$');

% All the permeabilities together
figure
plot(h,mu,h(1:end-1),dmuinc,h,dmu,'linewidth',2);
xlabel('$H\ [\mathrm{A/m}]$');
ylabel('$\mu\ [\mathrm{H/m}]$');
legend('$\mu_{\mathrm{ass}}$','$\mu_{\mathrm{inc}}$','$\mu_{\mathrm{diff}}$')


% Non-linear magnetic circuit with the characteristic above, fed by a
% sinusoidal voltage at 50 Hz: N turns, core section S, mean path length lung
%
N=10;
S=0.3*1e-2;
lung=((195-30)*2+(125-20)*2)*1e-3;
time=linspace(0,10*50e-3,1000);
dt=time(2)-time(1);
f=50;
w=2*pi*f;
v=sin(w*time);
R=1e-2;
%
B=zeros(size(time));
H=zeros(size(time));
i=zeros(size(time));
for n=2:length(time)
   B(n)=B(n-1)+v(n-1)/S*dt-R*i(n-1)/S*dt;   
   H(n)=interp1(b,h,B(n));
   i(n)=H(n)*lung/N;
end
Phi=B*S;
Fmm=N*i;
figure
plot(time,B,'linewidth',2)
xlabel('$\mathrm{Time}\ [\mathrm{s}]$')
ylabel('$B\ [\mathrm{T}]$')

figure
plot(time,H,'linewidth',2)
xlabel('$\mathrm{Time}\ [\mathrm{s}]$')
ylabel('$H\ [\mathrm{A/m}]$')

figure
plot(time,i)
xlabel('$\mathrm{Time}\ [\mathrm{s}]$')
ylabel('$i_\mu\ [\mathrm{A}]$')
grid on
axis([0.45 0.5 -12 12])
% inclusion at 0.85\linewidth (10.3 cm) -> canvas 13.7 cm
save_fig('Corrente_vuoto_trasformatore', 13.7, 8)

figure
plot(H,B,'linewidth',2)
xlabel('$H\ [\mathrm{A/m}]$')
ylabel('$B\ [\mathrm{T}]$')

figure
plot(Fmm,Phi,'linewidth',2)
xlabel('$F_{\mathrm{mm}}\ [\mathrm{A\cdot turns}]$')
ylabel('$\Phi\ [\mathrm{Wb}]$')