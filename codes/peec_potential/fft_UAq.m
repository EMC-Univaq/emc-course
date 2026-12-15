function [Trasformata]=fft_UAq(t,x)
% FFT_UAQ  Fourier transform of an aperiodic sampled signal.
%   Trasformata = fft_UAq(t,x) returns [f; X], the one-sided spectrum X(f)
%   of the samples x taken at the uniformly spaced times t, scaled by the
%   sampling interval so that X approximates the continuous transform.
fintem=t(size(t,2))-t(1); % length of the time window
ncampt=size(t,2);    % number of time samples (2^15)
dtem=t(2)-t(1);      % interval between two consecutive samples
%dtem=fintem/ncampt;    % in the time domain

frecamp=1/dtem;      % sampling frequency
fremax=frecamp/2;    % Nyquist frequency
frefond=1/fintem;    % interval between two consecutive samples in the
                     % frequency domain

t=(0:ncampt-1)*dtem;

% x is an APERIODIC function

% FFT of the APERIODIC function
XAA=fft(x)*dtem;
XA=XAA(1:ncampt/2+1);
% To agree with the phasor method the spectrum would have to be doubled
% from the second harmonic on
%XA(2:end)=2*XA(2:end);
f=(0:ncampt/2)*frefond; 
Trasformata=[f;XA];
