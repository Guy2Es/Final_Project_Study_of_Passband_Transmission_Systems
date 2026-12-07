close all;
clear all;

%% Paramètres généraux
Fs = 10000;          % Fréquence d'échantillonnage (Hz)
Rb = 2000;           % Débit binaire (bits/s)
fc = 2000;           % Fréquence porteuse (Hz)
M = 4;               % Ordre de modulation (QPSK)
k = log2(M);         % Bits par symbole (2)
Rs = Rb / k;         % Débit symbole (1000 bauds)
Ns = Fs / Rs;        % Facteur de suréchantillonnage (10 échantillons/symbole)

nb_bits = 100000;    % Nombre de bits (assez grand pour estimer le TEB jusqu'à 8 dB)
bits = randi([0 1], 1, nb_bits);

%% Etape 1 
% Mapping QPSK (Gray à moyenne nulle)
% Regroupement par paires : 1er bit -> voie I, 2ème bit -> voie Q
bits_resh = reshape(bits, 2, []);
I_sym = 2 * bits_resh(1, :) - 1; % 0 -> -1, 1 -> +1
Q_sym = 2 * bits_resh(2, :) - 1; % 0 -> -1, 1 -> +1
dk = I_sym + 1j * Q_sym;         % Symboles complexes

%% Suréchantillonnage et Filtrage de mise en forme (SRRC)
alpha = 0.35;
span = 8; % Longueur du filtre en symboles (troncature)
h = rcosdesign(alpha, span, Ns, 'sqrt');

suite_diracs = kron(dk, [1 zeros(1, Ns - 1)]);
xe = filter(h, 1, suite_diracs); % Enveloppe complexe en bande de base

%% Transposition sur fréquence porteuse (Passe-bande)

t = (0:length(xe) - 1) / Fs;
x = real(xe .* exp(1j * 2 * pi * fc * t));

%% Tracés temporels et spectraux 
figure('Name', 'Signaux bande de base et passe-bande');
subplot(3,1,1);
plot(t(1:200), real(xe(1:200))); grid on;
title('Enveloppe complexe - Voie en phase Re(x_e(t))');
xlabel('Temps (s)'); ylabel('Amplitude');

subplot(3,1,2);
plot(t(1:200), imag(xe(1:200))); grid on;
title('Enveloppe complexe - Voie en quadrature Im(x_e(t))');
xlabel('Temps (s)'); ylabel('Amplitude');

subplot(3,1,3);
plot(t(1:200), x(1:200)); grid on;
title('Signal transmis sur porteuse x(t)');
xlabel('Temps (s)'); ylabel('Amplitude');

figure('Name', 'DSP du signal QPSK passe-bande');
[DSP_x, f_axis] = pwelch(x, [], [], [], Fs, 'twosided', 'centered');
semilogy(f_axis, DSP_x); grid on;
title('Densité Spectrale de Puissance de x(t) (f_c = 2000 Hz)');
xlabel('Fréquence (Hz)'); ylabel('DSP (V^2/Hz)');

%% Validation de la chaîne SANS BRUIT (TEB doit être égal à 0)
% Démodulation en bande de base (Fig. 1)
r_I = x .* cos(2 * pi * fc * t);
r_Q = -x .* sin(2 * pi * fc * t);
r_bb = r_I + 1j * r_Q;

% Filtrage adapté (h est symétrique, donc h_r = h)
z = filter(h, 1, r_bb);

% Échantillonnage aux instants optimaux n0 + m*Ns
% Retard total des 2 filtres SRRC de longueur span*Ns + 1 : n0 = span*Ns + 1
n0 = span * Ns + 1;
z_ech = z(n0 : Ns : end);

% Décision (seuils optimaux à 0 pour I et Q)
I_dec = sign(real(z_ech)); I_dec(I_dec == 0) = 1;
Q_dec = sign(imag(z_ech)); Q_dec(Q_dec == 0) = 1;

% Demapping
bits_I_rec = (I_dec + 1) / 2;
bits_Q_rec = (Q_dec + 1) / 2;
bits_rec = reshape([bits_I_rec; bits_Q_rec], 1, []);

% Comparaison sur les bits valides (en retirant les 'span' derniers symboles tronqués)
nb_bits_valides = length(bits_rec);
TEB_sans_bruit = sum(bits(1:nb_bits_valides) ~= bits_rec) / nb_bits_valides;
fprintf('TEB sans bruit = %e (doit être 0)\n', TEB_sans_bruit);

%% Simulation AVEC BRUIT AWGN (Eb/N0 de 0 à 8 dB)
EbN0_dB = 0:1:8;
TEB_sim = zeros(size(EbN0_dB));
Px = mean(abs(x).^2); % Puissance du signal passe-bande x(t)

nb_erreurs_cible = 200; % Seuil minimal d'erreurs à accumuler
max_essais = 20 ;

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    
    % Variance du bruit selon l'équation (1) du sujet
    sigma_n2 = (Px * Ns) / (2 * log2(M) * EbN0_lin);

    total_erreurs = 0;
    total_bits    = 0;
    essais        = 0;
    
    % On répète tant qu'on n'a pas au moins 100 erreurs dans la limite de max_essais
    while (total_erreurs < nb_erreurs_cible) && (essais < max_essais)
        bruit = sqrt(sigma_n2) * randn(1, length(x));
    
        % Signal reçu bruité
        r = x + bruit;
    
        % Démodulation bande de base
        r_bb = r .* cos(2 * pi * fc * t) - 1j * r .* sin(2 * pi * fc * t);
    
        % Filtrage adapté et échantillonnage
        z = filter(h, 1, r_bb);
        z_ech = z(n0 : Ns : end);
    
        % Décision et demapping
        I_dec = sign(real(z_ech)); I_dec(I_dec == 0) = 1;
        Q_dec = sign(imag(z_ech)); Q_dec(Q_dec == 0) = 1;
        bits_rec = reshape([(I_dec + 1)/2; (Q_dec + 1)/2], 1, []);

        total_erreurs = total_erreurs + sum(bits(1:nb_bits_valides) ~= bits_rec);
        total_bits    = total_bits + nb_bits_valides;
        essais        = essais + 1 ;
    end
    
    %TEB_sim(idx) = sum(bits(1:nb_bits_valides) ~= bits_rec) / nb_bits_valides;
    % Calcul du TEB sur l'ensemble des essais cumulés
    TEB_sim(idx) = total_erreurs / total_bits;
end

% TEB théorique QPSK : Q(sqrt(2*Eb/N0)) = 0.5 * erfc(sqrt(Eb/N0))
TEB_theo = 0.5 * erfc(sqrt(10.^(EbN0_dB / 10)));

figure('Name', 'TEB QPSK Passe-Bande');
semilogy(EbN0_dB, TEB_sim, 'bo-', 'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, TEB_theo, 'r--', 'LineWidth', 1.5); grid on;
legend('TEB Simulé (Passe-bande)', 'TEB Théorique QPSK');
xlabel('E_b/N_0 (dB)'); ylabel('Taux d''Erreur Binaire (TEB)');
title('Performance en TEB de la chaîne QPSK sur porteuse');


%% ETAPE 2 : ÉQUIVALENT PASSE-BAS DE LA CHAÎNE QPSK (Fig. 2)

% On réutilise les paramètres (Fs, Rb, M, Ns, alpha, span, h) et 
% le signal filtré 'xe' générés à l'étape 1 !

%% Tracés de l'enveloppe complexe xe(t) et de sa DSP
figure('Name', 'Etape 2 - Enveloppe complexe xe(t)');
subplot(2,1,1);
plot(t(1:200), real(xe(1:200))); grid on; % Voie en phase de xe
title('Enveloppe complexe passe-bas - Voie I');
xlabel('Temps (s)'); ylabel('Amplitude');

subplot(2,1,2);
plot(t(1:200), imag(xe(1:200))); grid on; % Voie en quadrature de xe
title('Enveloppe complexe passe-bas - Voie Q');
xlabel('Temps (s)'); ylabel('Amplitude');

figure('Name', 'Etape 2 - DSP de xe(t)');
[DSP_xe, f_axis_bb] = pwelch(xe, [], [], [], Fs, 'twosided', 'centered');
semilogy(f_axis_bb, DSP_xe); grid on;
title('DSP de l''enveloppe complexe x_e(t) (centrée en 0 Hz)');
xlabel('Fréquence (Hz)'); ylabel('DSP (V^2/Hz)');

%% Validation SANS BRUIT (TEB doit être égal à 0)
% Plus de descente en fréquence 
% On passe directement xe dans le filtre plus r_bb
z_bb_sb = filter(h, 1, xe);
z_ech_sb = z_bb_sb(n0 : Ns : end); % Même instant optimal n0 que pour l'étape 1

I_dec_sb = sign(real(z_ech_sb)); I_dec_sb(I_dec_sb == 0) = 1;
Q_dec_sb = sign(imag(z_ech_sb)); Q_dec_sb(Q_dec_sb == 0) = 1;
bits_rec_sb = reshape([(I_dec_sb + 1)/2; (Q_dec_sb + 1)/2], 1, []);

TEB_bb_sans_bruit = sum(bits(1:length(bits_rec_sb)) ~= bits_rec_sb) / length(bits_rec_sb);
fprintf('TEB passe-bas sans bruit = %e\n', TEB_bb_sans_bruit);

%% Simulation AVEC BRUIT COMPLEXE AWGN (Eb/N0 de 0 à 8 dB)
TEB_sim_bb = zeros(size(EbN0_dB));
Pxe = mean(abs(xe).^2); % Puissance de xe (dans Eq. 2)

nb_erreurs_cible = 200; % Seuil minimal d'erreurs à accumuler
max_essais = 20 ;

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    
    % Variance du bruit sur chaque voie I et Q suit Eq.2 du sujet :
    sigma_nI2 = (Pxe * Ns) / (2 * log2(M) * EbN0_lin); 
    
    total_erreurs = 0;
    total_bits    = 0;
    essais        = 0;
    
    % On répète tant qu'on n'a pas au moins 100 erreurs dans la limite de max_essais
    while (total_erreurs < nb_erreurs_cible) && (essais < max_essais)

        % Génération du bruit complexe n(t) = nI(t) + j*nQ(t)
        nI = sqrt(sigma_nI2) * randn(1, length(xe));
        nQ = sqrt(sigma_nI2) * randn(1, length(xe)); % Même variance et même longueur
        bruit_complexe = nI + 1j * nQ;
        
        % Signal reçu complexe
        r_bb = xe + bruit_complexe;
        
        % Filtrage et échantillonnage
        z_bb = filter(h, 1, r_bb);
        z_ech = z_bb(n0 : Ns : end);
        
        % Sauvegarde des échantillons pour tracer la constellation à Eb/N0 = 6 dB
        % 6 dB arbitrairement, tout en étant un compromis ok entre le début
        % trop bruité et à 8 dB où les nuages peuvent être trop resserrés et
        % pas lisibles

        if (EbN0_dB(idx) == 6) && (essais == 0)
            z_constellation = z_ech;
        end
    
        % Décision et demapping
        I_dec = sign(real(z_ech)); I_dec(I_dec == 0) = 1;
        Q_dec = sign(imag(z_ech)); Q_dec(Q_dec == 0) = 1;
        bits_rec = reshape([(I_dec + 1)/2; (Q_dec + 1)/2], 1, []);

        total_erreurs = total_erreurs + sum(bits(1:nb_bits_valides) ~= bits_rec);
        total_bits    = total_bits + nb_bits_valides;
        essais        = essais + 1;
    end 
    % Calcul du TEB sur l'ensemble des essais cumulés
    TEB_sim_bb(idx) = total_erreurs / total_bits;
    %TEB_sim_bb(idx) = sum(bits(1:length(bits_rec)) ~= bits_rec) / length(bits_rec);
end

%% Tracé de la constellation (à Eb/N0 = 6 dB)
figure('Name', 'Etape 2 - Constellation QPSK');
scatter(real(z_constellation),imag(z_constellation) , 5 , 'filled'); grid on; axis equal;
title('Constellation QPSK en sortie d''échantillonnage (E_b/N_0 = 6 dB)');
xlabel('Voie en phase (I)'); ylabel('Voie en quadrature (Q)');

%% Comparaison des TEB : Passe-bande vs Équivalent Passe-bas
figure('Name', 'Etape 2 - Comparaison TEB');
semilogy(EbN0_dB, TEB_sim, 'bo-', 'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, TEB_sim_bb, 'gx-', 'LineWidth', 1.5, 'MarkerSize', 8);
semilogy(EbN0_dB, TEB_theo, 'r:', 'LineWidth', 1.5); grid on;
legend('TEB Passe-bande (Étape 1)', 'TEB Équivalent Passe-bas (Étape 2)', 'TEB Théorique');
xlabel('E_b/N_0 (dB)'); ylabel('TEB');
title('Validation de l''équivalence passe-bas / passe-bande (QPSK)');


%% ETAPE 3 : chaines 4-ASK, 8-PSK and 16 QAM 

% Paramètres
Fs = 12000;      % Fréquence d'échantillonnage (Hz)
Rb = 6000;       % Débit binaire (bps)
fc = 3000;       % Fréquence porteuse (Hz)
% pas de valeur imposée, doit respecter critère de Shannon-Nyquist (Fs > 2[fc+ B / 2]) 

nb_bits = 120000;    % Nombre total de bits générés (dois être divisible par 2, 3, 4 donc PPCM 12, on prend un multipel de 12)
bits = randi([0 1], 1, nb_bits);

M = [4, 8, 16];  % Ordres : 4-ASK, 8-PSK, 16-QAM

Rs = Rb ./ log2(M); % Débits symboles : [3000, 2000, 1500] bauds
Ns = Fs ./ Rs;      % Facteurs de suréchantillonnage : [4, 6, 8]


%% CHAÎNE 4-ASK (indice 1)

M_ask  = M(1);        % = 4
Ns_ask = Ns(1);       % = 4
k_ask  = log2(M(1));  % = 2

% regroupe les bits par paires -> entier de 0 à 3
bits_resh = reshape(bits, k_ask, []);
sym_idx = 2 * bits_resh(1, :) + bits_resh(2, :); % '00'->0, '01'->1, '10'->2, '11'->3

% Mapping 4-ASK Gray : 0->-3, 1->-1, 3->+1, 2->+3 
dk = pammod(sym_idx, M_ask, 0, 'gray'); % pammod() le fait direct, plutot que faire des if else en chaine

h = rcosdesign(alpha, span, Ns_ask, 'sqrt');
suite_diracs = kron(dk, [1 zeros(1, Ns_ask - 1)]);
xe = filter(h, 1, suite_diracs);

t = (0:length(xe) - 1) / Fs;
x = real(xe .* exp(1j * 2 * pi * fc * t));

Px = mean(abs(x).^2);
n0 = span * Ns_ask + 1;
TEB_sim = zeros(size(EbN0_dB));

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    
    % Variance du bruit (tjrs meme formule Eq. 1)
    sigma_n2 = (Px * Ns_ask) / (2 * k_ask * EbN0_lin);
    bruit = sqrt(sigma_n2) * randn(1, length(x));
    
    r = x + bruit;
    
    % Démodulation bande de base (x2 pour virer le facteur 1/2 qui est arrivé avec le cos^2 de xe*exp)
    r_bb = 2 * (r .* cos(2 * pi * fc * t));
    
    z = filter(h, 1, r_bb);
    z_ech = z(n0 : Ns_ask : end);
    
    % Décision et demapping Gray (seuils auto à -2, 0, +2)
    sym_dec = pamdemod(real(z_ech), M_ask, 0, 'gray');
    bits_rec = reshape([floor(sym_dec / 2); mod(sym_dec, 2)], 1, []);
    
    nb_bits_valides = length(bits_rec);
    TEB_sim(idx) = sum(bits(1:nb_bits_valides) ~= bits_rec) / nb_bits_valides;
end

% Save et TEB théorique pour 4-ASK
x_ask        = x;
TEB_ask      = TEB_sim;
TEB_theo_ask = (3/4) * qfunc(sqrt((4/5) * 10.^(EbN0_dB / 10)));

%% CHAÎNE 8-PSK (indice 2)

M_psk  = M(2);         % = 8
Ns_psk = Ns(2);        % = 6
k_psk  = log2(M_psk);  % = 3

% Regroupement des bits en triplets -> de 0 et 7
bits_resh = reshape(bits, k_psk, []);
sym_idx = 4 * bits_resh(1, :) + 2 * bits_resh(2, :) + bits_resh(3, :);

% Mapping 8-PSK Gray sur le cercle unité
dk = pskmod(sym_idx, M_psk, 0, 'gray');

h = rcosdesign(alpha, span, Ns_psk, 'sqrt');
suite_diracs = kron(dk, [1 zeros(1, Ns_psk - 1)]);
xe = filter(h, 1, suite_diracs);

t = (0:length(xe) - 1) / Fs;
x = real(xe .* exp(1j * 2 * pi * fc * t));

Px = mean(abs(x).^2);
n0 = span * Ns_psk + 1;
TEB_sim = zeros(size(EbN0_dB));

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    
    % Variance du bruit (tjrs meme formule Eq. 1)
    sigma_n2 = (Px * Ns_psk) / (2 * k_psk * EbN0_lin);
    bruit = sqrt(sigma_n2) * randn(1, length(x));
    
    r = x + bruit;
    
    % Démodulation bande de base complexe (I et Q, avec facteur 2)
    r_bb = 2 * (r .* cos(2 * pi * fc * t) - 1j * r .* sin(2 * pi * fc * t));
    
    z = filter(h, 1, r_bb);
    z_ech = z(n0 : Ns_psk : end);
    
    % Décision et demapping Gray 
    sym_dec = pskdemod(z_ech, M_psk, 0, 'gray');
    
    % Reconversion des entiers (0..7) en 3 bits (b1, b2, b3)
    b1 = floor(sym_dec / 4);
    b2 = floor(mod(sym_dec, 4) / 2);
    b3 = mod(sym_dec, 2);
    bits_rec = reshape([b1; b2; b3], 1, []);
    
    nb_bits_valides = length(bits_rec);
    TEB_sim(idx) = sum(bits(1:nb_bits_valides) ~= bits_rec) / nb_bits_valides;
end

% Save et TEB théorique 8-PSK
x_psk        = x;
TEB_psk      = TEB_sim;
TEB_theo_psk = (2/3) * qfunc(sqrt(6 * (sin(pi/8)^2) * 10.^(EbN0_dB / 10)));

%% CHAÎNE 16-QAM (indice 3)

M_qam  = M(3);         % = 16
Ns_qam = Ns(3);        % = 8
k_qam = log2(M_qam) ;  % = 4

% Regroupement des bits par 4 -> de 0 et 15
bits_resh = reshape(bits, k_qam, []);
sym_idx = 8 * bits_resh(1, :) + 4 * bits_resh(2, :) + 2 * bits_resh(3, :) + bits_resh(4, :);

% Mapping 16-QAM Gray (grille -3, -1, +1, +3 sur I et Q)
dk = qammod(sym_idx, M_qam, 'gray');

h = rcosdesign(alpha, span, Ns_qam, 'sqrt');
suite_diracs = kron(dk, [1 zeros(1, Ns_qam - 1)]);
xe = filter(h, 1, suite_diracs);

t = (0:length(xe) - 1) / Fs;
x = real(xe .* exp(1j * 2 * pi * fc * t));

Px = mean(abs(x).^2);
n0 = span * Ns_qam + 1;
TEB_sim = zeros(size(EbN0_dB));

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    
    % Variance du bruit (tjrs meme formule Eq. 1)
    sigma_n2 = (Px * Ns_qam) / (2 * k_qam * EbN0_lin);
    bruit = sqrt(sigma_n2) * randn(1, length(x));
    
    r = x + bruit;
    
    % Démodulation bande de base complexe (I et Q, avec facteur 2)
    r_bb = 2 * (r .* cos(2 * pi * fc * t) - 1j * r .* sin(2 * pi * fc * t));
    
    z = filter(h, 1, r_bb);
    z_ech = z(n0 : Ns_qam : end);
    
    % Décision et demapping Gray 
    sym_dec = qamdemod(z_ech, M_qam, 'gray');
    
    % Reconversion des entiers (0..7) en 3 bits (b1, b2, b3)
    b1 = floor(sym_dec / 8);
    b2 = floor(mod(sym_dec, 8) / 4);
    b3 = floor(mod(sym_dec, 4) / 2);
    b4 = mod(sym_dec, 2) ;
    bits_rec = reshape([b1; b2; b3; b4], 1, []);
    
    nb_bits_valides = length(bits_rec);
    TEB_sim(idx) = sum(bits(1:nb_bits_valides) ~= bits_rec) / nb_bits_valides;
end

% Save et TEB théorique 16-QAM
x_qam        = x;
TEB_qam      = TEB_sim;
TEB_theo_qam = (3/4) * qfunc(sqrt((4/5) * 10.^(EbN0_dB / 10)));

%% QPSK pour comparaison (avec nouveaux params Fs = 12kHz; Rb = 6kbps)

M_qpsk  = M(1);
Ns_qpsk = Ns(1);

bits_resh = reshape(bits, 2, []);
I_sym = 2 * bits_resh(1, :) - 1; % 0 -> -1, 1 -> +1
Q_sym = 2 * bits_resh(2, :) - 1; % 0 -> -1, 1 -> +1
dk = I_sym + 1j * Q_sym;         % Symboles complexes

h = rcosdesign(alpha, span, Ns_qpsk, 'sqrt');
suite_diracs = kron(dk, [1 zeros(1, Ns_qpsk - 1)]);
xe = filter(h, 1, suite_diracs); % Enveloppe complexe en bande de base

t = (0:length(xe) - 1) / Fs;
x = real(xe .* exp(1j * 2 * pi * fc * t));

Px = mean(abs(x).^2);
n0 = span * Ns_qpsk + 1;
TEB_sim = zeros(size(EbN0_dB));

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    
    % Variance du bruit selon l'équation (1) du sujet
    sigma_n2 = (Px * Ns_qpsk) / (2 * log2(M_qpsk) * EbN0_lin);
    bruit = sqrt(sigma_n2) * randn(1, length(x));
    
    % Signal reçu bruité
    r = x + bruit;
    
    % Démodulation bande de base
    r_bb = r .* cos(2 * pi * fc * t) - 1j * r .* sin(2 * pi * fc * t);
    
    % Filtrage adapté et échantillonnage
    z = filter(h, 1, r_bb);
    z_ech = z(n0 : Ns_qpsk: end);
    
    % Décision et demapping
    I_dec = sign(real(z_ech)); I_dec(I_dec == 0) = 1;
    Q_dec = sign(imag(z_ech)); Q_dec(Q_dec == 0) = 1;
    bits_rec = reshape([(I_dec + 1)/2; (Q_dec + 1)/2], 1, []);
    
    nb_bits_valides = length(bits_rec);
    TEB_sim(idx) = sum(bits(1:nb_bits_valides) ~= bits_rec) / nb_bits_valides;
end

% save des valeurs pour comparaison
x_qpsk   = x;
TEB_qpsk = TEB_sim;

%% COMPARAISONS FINALES (DSP ET TEB) 

% A. Comparaison des Densités Spectrales de Puissance (DSP)
[DSP_qpsk, f_axis] = pwelch(x_qpsk, [], [], [], Fs, 'twosided', 'centered');
[DSP_ask,  ~]      = pwelch(x_ask,  [], [], [], Fs, 'twosided', 'centered');
[DSP_psk,  ~]      = pwelch(x_psk,  [], [], [], Fs, 'twosided', 'centered');
[DSP_qam,  ~]      = pwelch(x_qam,  [], [], [], Fs, 'twosided', 'centered');

figure('Name', 'Etape 3 - Comparaison des DSP');
semilogy(f_axis, DSP_qpsk, 'b', 'LineWidth', 1.2); hold on;
semilogy(f_axis, DSP_ask,  'r', 'LineWidth', 1.2);
semilogy(f_axis, DSP_psk,  'g', 'LineWidth', 1.2);
semilogy(f_axis, DSP_qam,  'k', 'LineWidth', 1.5); grid on;
legend('QPSK (M=4, Rs=3000 Bd)', '4-ASK (M=4, Rs=3000 Bd)', ...
       '8-PSK (M=8, Rs=2000 Bd)', '16-QAM (M=16, Rs=1500 Bd)');
xlabel('Fréquence (Hz)'); ylabel('DSP (V^2/Hz)');
title('Comparaison des DSP à débit binaire égal (R_b = 6000 bps, f_c = 3000 Hz)');

% B. Comparaison des courbes de TEB (Simulés vs Théoriques)
figure('Name', 'Etape 3 - Comparaison des TEB');
semilogy(EbN0_dB, TEB_qpsk, 'bo-', 'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, TEB_theo, 'b:',  'LineWidth', 1.2);

semilogy(EbN0_dB, TEB_ask,      'rs-', 'LineWidth', 1.5);
semilogy(EbN0_dB, TEB_theo_ask, 'r:',  'LineWidth', 1.2);

semilogy(EbN0_dB, TEB_psk,      'g^-', 'LineWidth', 1.5);
semilogy(EbN0_dB, TEB_theo_psk, 'g:',  'LineWidth', 1.2);

semilogy(EbN0_dB, TEB_qam,      'kd-', 'LineWidth', 1.5);
semilogy(EbN0_dB, TEB_theo_qam, 'k:',  'LineWidth', 1.2); grid on;

legend('QPSK Sim', 'QPSK Théo', '4-ASK Sim', '4-ASK Théo', ...
       '8-PSK Sim', '8-PSK Théo', '16-QAM Sim', '16-QAM Théo', 'Location', 'southwest');
xlabel('E_b/N_0 (dB)'); ylabel('Taux d''Erreur Binaire (TEB)');
title('Comparaison des performances en TEB (QPSK, 4-ASK, 8-PSK, 16-QAM)');

%% ETAPE 4 Equivalent low pass of 4-ASK, 8-PSK and 16 QAM

