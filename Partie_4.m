%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%       Projet implantation couche WIFI                                   %
%       Ugo VAN DORPE        Laura GEHRKE                                 %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


clear all;
close all;

%%% Partie 4/

%tableau des valeurs de Eb/N0
EbN0_dB = 0:0.1:10;
EbN0 = 10.^(EbN0_dB/10);

teb = zeros(1, length(EbN0));

for i = 1:1:length(EbN0)
    teb(i) = fonction_partie_4(EbN0(i));
end

% TEB théorique QPSK sur canal de Rayleigh (égalisation ZF, canal connu)
EbN0_dB_th = 0:0.1:10;
EbN0_th = 10.^(EbN0_dB_th/10);
TEB_rayleigh = 0.5*(1 - sqrt(EbN0_th./(1+EbN0_th)));

% TEB théorique QPSK sur canal AWGN (pour comparaison)
TEB_awgn = 0.5*erfc(sqrt(EbN0_th));

figure(1)
semilogy(EbN0_dB, teb, 'r', ...
    EbN0_dB_th, TEB_rayleigh, 'b', ...
    EbN0_dB_th, TEB_awgn, 'k--')
grid on;
legend('TEB simulé (canal TGn B)', 'TEB théorique Rayleigh', 'TEB théorique AWGN')
xlabel('Eb/N0 (dB)'); ylabel('TEB');
title('OFDM sur canal TGn modèle B, égaliseur ZF');


