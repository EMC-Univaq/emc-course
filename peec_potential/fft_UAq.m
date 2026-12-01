function [Trasformata]=fft_UAq(t,x)
% tale funzione trasforma secondo Fourier il segnalen aperiodico
fintem=t(size(t,2))-t(1); % lungh. finestra temporale
ncampt=size(t,2);    % n. di camp. nel tempo (2^15)
dtem=t(2)-t(1);      % intervallo tra due camp. consecutivi
%dtem=fintem/ncampt;    % nel dominio del tempo

frecamp=1/dtem;      % freq di campionamento
fremax=frecamp/2;    % freq di Nyquist
frefond=1/fintem;    % Interv. fra due campioni consec. nel
                     % dominio della freq.

t=(0:ncampt-1)*dtem;

% vett è una funzione APERIODICA

% faccio la FFT
% della funzione APERIODICA
XAA=fft(x)*dtem;
XA=XAA(1:ncampt/2+1);
% Per mettere d'accordo il risultato col metodo dei fasori è necessario
% raddoppiare lo spettro dalla seconda armonica
%XA(2:end)=2*XA(2:end);
f=(0:ncampt/2)*frefond; 
Trasformata=[f;XA];
