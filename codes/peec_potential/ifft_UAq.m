function[Antitrasformata]=ifft_UAq(f,X,plotta,titolo)
% IFFT_UAQ  Inverse Fourier transform of an aperiodic signal.
%   Antitrasformata = ifft_UAq(f,X,plotta,titolo) returns [t; x(t)] from the
%   one-sided spectrum X(f) given at the uniformly spaced frequencies f, as
%   produced by fft_UAq.m.
%   plotta  1 to plot the signal in time, 0 otherwise
%   titolo  title of the plot

XA=X;
% If the spectrum had been doubled from the second harmonic on to agree
% with the phasor method, it would now have to be halved
%XA(2:end)=0.5*XA(2:end);

% construction of the two-sided spectrum XBB from the one-sided XA
n=length(XA);
XA1=XA(1);
XANYQ=XA(n);
XAPPO=XA(2:n-1);
XAPPO1=fliplr(XAPPO);
XAPPO1=conj(XAPPO1);
XBB=[XA1 XAPPO XANYQ XAPPO1];
nb=length(XBB);
XB=XBB(1:nb/2+1);

frefond=f(2)-f(1);  % interval between two consecutive samples in the
                    % frequency domain
                    

% IFFT
xx=ifft(XBB)*frefond*nb;

% parameters of the time axis
fintem=1/frefond;
dtem=fintem/nb;
tb=(0:nb-1)*dtem;
Antitrasformata=[tb; real(xx)];

if plotta==1
figure;
plot(tb,real(xx),'r');
grid;
title(titolo,'Interpreter','latex');
xlabel('$t$ [s]','Interpreter','latex');
ylabel('signal (IFFT) [V]','Interpreter','latex');
end;
