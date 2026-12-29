%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%       Projet implantation couche WIFI                                   %
%       Ugo VAN DORPE        Laura GEHRKE                                 %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%% Fonction partie 5/


function TEB = fonction_partie_5(EbN0)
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

        % Ajout du codage convolutif (3,1/2)
        treillis = poly2trellis(3,[5,7]);
        X_code = convenc(X,treillis);

        X_symb = (1-2*X_code(1:2:end)) + 1j*(1-2*X_code(2:2:end));   %  Mapping QPSK
        signal = [];
        % Emission sur 48 porteuses

        for k = 0:1:Nofdm-1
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
        HF = zeros(Nofdm, N);                                % réponse fréquentielle du canal pour chaque symbole OFDM
        for k = 0:1:Nofdm-1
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
        for k= 0:1: Nofdm-1
            temp1 = SignalSortieCanal(k*(N + length_cp) + 1 : (k+1)*(N + length_cp)); %On prend les symboles de la k-ème porteuse
            vect_sans_prefixe = temp1(length_cp + 1 : end); %On enlève les length_cp premiers symboles (prefixe)
            Signal_sans_prefixe = [Signal_sans_prefixe vect_sans_prefixe];
        end
        signal_symb = [];
        % FFT pour retrouver les symboles
        for k = 0 : 1 : Nofdm-1
            temp = Signal_sans_prefixe(k*N +1 : (k+1)*N); %vecteur de taille N
            vect_symb_r = fft(temp);
            vect_symb_r = vect_symb_r./HF(k+1,:);                  
            signal_symb = [signal_symb vect_symb_r(idx_utiles)]; % Vecteur de symbole
        end
        %Demapping QPSK
        b1 = real(signal_symb) < 0;
        b2 = imag(signal_symb) < 0;
        a = [b1;b2];
        X_t = double(a(:).');
        X_hat = vitdec(X_t, treillis, 5*3, 'trunc', 'hard');

                         
        TEB = mean(X ~= X_hat);
end




% fonction qui s'occupe de générer le canal 
% Paramètres :
% - p : vecteur de taille (1,8), puissance des différends trajets
% - tap : vecteur de taille (1,8), retard des différends trajets
function h = canal(p, tap)
    h = zeros(1, max(tap)+1);
    for i = 1:numel(p)
        h(tap(i)+1) = h(tap(i)+1) + sqrt(p(i)/2)*(randn + 1j*randn);
    end
end