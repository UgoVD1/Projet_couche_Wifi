%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%       Projet implantation couche WIFI                                   %
%       Ugo VAN DORPE        Laura GEHRKE                                 %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%





%%% Fonction partie 4/
function TEB = teb_avec_canal(EbN0)
    N = 64; % Nombre de porteuse
    Nu = 48;
    M = 4;
    Nofdm = 1000;
    Nbits = Nofdm*Nu*log2(M); % Nombre de bits
    X = randi([0,1],1,Nbits); % Information binaire    
    length_cp = 16; % longeur de l'intervalle
    
    idx_utiles = [2:7,9:21,23:27,39:43,45:57,59:64];
    
    %EbN0 = 5;
    % Mapping QPSK
    X_symb = (1-2*X(1:2:end)) + 1j*(1-2*X(2:2:end));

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

    tau = [0 10 20 30 50 80 110 140 170];
    pdB = [0 -5.4 -10.8 -16.2 -21.6 -27 -32.4 -37.8 -43.2];
    p = 10.^(pdB/10);
    p = p/sum(p);
    Ts = 50;
    tap = round(tau/Ts);
    hf = zeros(1,numel(signal));
    SignalSortieCanal = zeros(1,numel(signal));
    
    % Passage dans le canal
    for k = 0:1:Nofdm-1
        hc = canal(p,tap);
        hf(k+1,:) = fft(hc,N);
        SignalSortieCanal(k*(N+length_cp)+1:(k+1)*(N+length_cp)) = filter(hc,1,signal);
    end

    % Ajout du bruit additif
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
    for k = 0 : 1 : Nofdm -1
        temp = Signal_sans_prefixe(k*N +1 : (k+1)*N); %vecteur de taille N 
        vect_symb_r = fft(temp);
        vect_symb_egalise = vect_symb_r./hf(k+1,:); %Egalisation
        vect_symb_egalise = vect_symb_egalise(idx_utiles);
        signal_symb = [signal_symb vect_symb_egalise]; % Vecteur de symbole
    end

    %Demapping QPSK
    b1 = real(signal_symb) < 0;
    b2 = imag(signal_symb) < 0;

    a = [b1;b2];
    X_t = a(:).';
    
    [~,TEB] = biterr(X,X_t);
end


function h = canal(variances, delays)
    h = zeros(1, max(delays)+1);
    for i = 1:1:numel(variances)
         beta_k = sqrt(variances(i)/2)*(randn() + 1j*randn());
         h(delays(i)+1) = h(delays(i)+1) + beta_k;
    end
    h = sqrt(variances / 2) .* (randn(size(variances)) + 1j*randn(size(variances)));

    %h=[];
    %for k = 1:1:numel(variances)
        %beta_k = sqrt(variances(k)/2)*(randn() + 1j*randn());
        %h = [h beta_k zeros(1,delays(k))];
    %end

end