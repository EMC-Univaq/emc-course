function[Antitrasformata]=ifft_UAq(f,X,plotta,titolo)
% tale funzione antitrasforma secondo Fourier il segnale aperiodico trasformato X(f)
% plotta è un vettore dal quale si conosce quali grafici si vuole visualizzare
% titolo è la stringa contenente il titolo dei grafici
% se è 1 elemento #1 -> plotta segnale nel tempo

XA=X;
% Per mettere d'accordo il risultato col metodo dei fasori è stato necessario
% raddoppiare lo spettro dalla seconda armonica. Dunque ora lo si deve
% dimezzare
%XA(2:end)=0.5*XA(2:end);

% costruzione di XAA BILATERO(chiamato XBB) da XA MONOLATERO
n=length(XA);
XA1=XA(1);
XANYQ=XA(n);
XAPPO=XA(2:n-1);
XAPPO1=fliplr(XAPPO);
XAPPO1=conj(XAPPO1);
XBB=[XA1 XAPPO XANYQ XAPPO1];
nb=length(XBB);
XB=XBB(1:nb/2+1);

frefond=f(2)-f(1);  % Interv. fra due campioni consec. nel
                    % dominio della freq.
                    

% eseguo la IFFT
xx=ifft(XBB)*frefond*nb;

% ridefinico i parametri per il plot nel tempo
fintem=1/frefond;
dtem=fintem/nb;
tb=(0:nb-1)*dtem;
Antitrasformata=[tb; real(xx)];

if plotta==1
figure;
plot(tb,real(xx),'r');
grid;
title(titolo);
xlabel('tempo [s]');
ylabel('segnale (IFFT) [V]');
end;
