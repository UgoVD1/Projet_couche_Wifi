%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%       Projet implantation couche WIFI                                   %
%       Ugo VAN DORPE        Laura GEHRKE                                 %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


clear all;
close all;

%%% Partie 3/

%tableau des valeurs de Eb/N0
EbN0_dB = 0:0.1:10;
EbN0 = 10.^(EbN0_dB/10);

teb = zeros(1, length(EbN0));

for i = 1:1:length(EbN0)
    teb(i) = fonction_partie_3(EbN0(i));
end

%TEB théorique QPSK
EbN0_dB_th = 0:0.1:10;
TEB_th = 0.5*erfc(sqrt(10.^(EbN0_dB_th/10))); % = Q(sqrt(Eb/N0))

%Affichage
figure(1)
semilogy(EbN0_dB,teb,'r')
hold on
semilogy(EbN0_dB_th,TEB_th, 'b')
grid on;
legend("TEB simulé", "TEB théorique")
xlabel('Eb/N0');
ylabel('TEB');


