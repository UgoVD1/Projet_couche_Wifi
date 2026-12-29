%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%       Projet implantation couche WIFI                                   %
%       Ugo VAN DORPE                                                     %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%% Fonction partie 3/


function TEB = fonction_partie_3(EbN0)
    N = 64; % Nombre de porteuse
    Nbits = 10000*N; % Nombre de bits
    X = randi([0,1],1,Nbits); % Information binaire
    Fs = 1; % Fréquence d'échantillonage en Hz      
    length_cp = 16; % longeur de l'intervalle
    Nu = 48;
    M = 4;

    % Mapping QPSK
    X_symb = (1-2*X(1:2:end)) + 1j*(1-2*X(2:2:end));

    signal = [];

    % Emission sur 48 porteuses
    
    for k = 0:1:Nbits/(2*N)-1
        vect_symb = zeros(1,N);
        vect_symb([2:7,9:21,23:27,39:43,45:57,59:64]) = X_symb([k*N+2:k*N+7, k*N+9:k*N+21, k*N+23:k*N+27, k*N+39:k*N+43, k*N+45:k*N+57, k*N+59:k*N+64]);
        vect_symb = X_symb(k*N +1 : (k+1)*N);
        vect_ech = ifft(vect_symb);
        prefixe = vect_ech(end - length_cp + 1: end); %ajout du préfixe cyclique
        signal = [signal prefixe vect_ech];
    end

    %Puissance du signal émis
    P = mean(abs(signal).^2);

    %Puissance du bruit
    Pne = (N/Nu)*P/(log2(M)*EbN0);

   

    % Passage dans le canal
    SignalSortieCanal = signal;

    % ajout du bruit
    n = numel(SignalSortieCanal);
    bruit = sqrt(Pne/2)*(randn(1,n)+1j*randn(1,n));
    SignalSortieCanal = SignalSortieCanal + bruit;

    % Reception du signal

    %Suppression du prefixe

    Signal_sans_prefixe = [];
    for k= 0:1: Nbits/(2*N)-1
        temp1 = SignalSortieCanal(k*(N + length_cp) + 1 : (k+1)*(N + length_cp)); %On prend les symboles de la k-ème porteuse
        vect_sans_prefixe = temp1(length_cp + 1 : end); %On enlève les length_cp premiers symboles (prefixe)
        Signal_sans_prefixe = [Signal_sans_prefixe vect_sans_prefixe];
    end

    signal_symb = [];

    % FFT pour retrouver les symboles
    for k = 0 : 1 : Nbits/(2*N) -1
        temp = Signal_sans_prefixe(k*N +1 : (k+1)*N); %vecteur de taille N 
        vect_symb_r = fft(temp);
        signal_symb = [signal_symb vect_symb_r]; % Vecteur de symbole
    end

    %Demapping QPSK
    b1 = real(signal_symb) < 0;
    b2 = imag(signal_symb) < 0;

    a = [b1;b2];
    X_t = a(:).';
    
    [~,TEB] = biterr(X,X_t);
end