%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%       Projet implantation couche WIFI                                   %
%       Ugo VAN DORPE        Laura GEHRKE                                 %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%% Fonction partie 4/

function TEB = fonction_partie_4(EbN0)

    %a VOIR LA COURBE THÉORIQUE : PROBLÈME D'ÉCHELLE
    Nbits = 48000; % Nombre de bits
    Nu = 48;
    Nofdm = 2*Nbits/(2*Nu);

    N = 64; % Nombre de porteuse
    X = randi([0,1],1,Nbits); % Information binaire
    Fs = 1; % Fréquence d'échantillonage en Hz
    length_cp = 16; % longeur de l'intervalle


    M = 4;
    idx_utiles = [2:7,9:21,23:27,39:43,45:57,59:64];
    % Mapping QPSK
    X_symb = (1-2*X(1:2:end)) + 1j*(1-2*X(2:2:end));
    signal = [];
    idx_utiles = [2:7,9:21,23:27,39:43,45:57,59:64];

    % Emission sur 48 porteuses

    for k = 0:1:Nbits/(2*N)-1
        vect_symb = zeros(1,N);
        vect_symb(idx_utiles) = X_symb(k*Nu+1:(k+1)*Nu); 
        vect_ech = ifft(vect_symb);
        prefixe = vect_ech(end - length_cp + 1: end); %ajout du préfixe cyclique
        signal = [signal prefixe vect_ech];
    end
    %Puissance du signal émis
    P = mean(abs(signal).^2);
    %Puissance du bruit
    Pne = (N/Nu)*P/(log2(M)*EbN0);

    % Passage dans le canal                                    
    tau = [0 10 20 30 50 80 110 140 170];                      % retards des trajets (ns)
    pdB = [0 -5.4 -10.8 -16.2 -21.6 -27 -32.4 -37.8 -43.2];    % puissances relatives (dB)
    p = 10.^(pdB/10);
    p = p/sum(p);                                              % puissance moyenne totale du canal = 1
    Ts = 50;                                                   % période d'échantillonnage (ns), Fe = 20 MHz
    tap = round(tau/Ts);                                       % retards en nombre d'échantillons
    SignalSortieCanal = zeros(1,numel(signal));
    HF = zeros(Nbits/(2*N), N);                                % réponse fréquentielle du canal pour chaque symbole OFDM
    for k = 0:1:Nbits/(2*N)-1
        hc = canal(p,tap);                                     % nouvelle réalisation de Rayleigh par symbole OFDM
        HF(k+1,:) = fft(hc,N);
        bloc = signal(k*(N + length_cp) + 1 : (k+1)*(N + length_cp));
        SignalSortieCanal(k*(N + length_cp) + 1 : (k+1)*(N + length_cp)) = filter(hc,1,bloc);
    end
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
        vect_symb_r = vect_symb_r./HF(k+1,:);                  
        signal_symb = [signal_symb vect_symb_r]; % Vecteur de symbole
    end
    %Demapping QPSK
    b1 = real(signal_symb) < 0;
    b2 = imag(signal_symb) < 0;
    a = [b1;b2];
    X_t = a(:).';


    utiles = false(1,N);
    utiles([2:7,9:21,23:27,39:43,45:57,59:64]) = true;
    masque_symb = repmat(utiles, 1, Nbits/(2*N));               % un booléen par symbole QPSK
    masque_bits = [masque_symb; masque_symb];
    masque_bits = masque_bits(:).';                             % un booléen par bit
    [~,TEB] = biterr(X(masque_bits), X_t(masque_bits));
end


function h = canal(p, tap)
    h = zeros(1, max(tap)+1);
    for i = 1:1:numel(p)
        h(tap(i)+1) = h(tap(i)+1) + sqrt(p(i)/2)*(randn() + 1j*randn()); % trajets de Rayleigh, sommés s'ils tombent sur le même échantillon
    end
end
