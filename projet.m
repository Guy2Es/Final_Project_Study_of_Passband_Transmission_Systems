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

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    
    % Variance du bruit selon l'équation (1) du sujet
    sigma_n2 = (Px * Ns) / (2 * log2(M) * EbN0_lin);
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
    
    TEB_sim(idx) = sum(bits(1:nb_bits_valides) ~= bits_rec) / nb_bits_valides;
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

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    
    % Variance du bruit sur chaque voie I et Q suit Eq.2 du sujet :
    sigma_nI2 = (Pxe * Ns) / (2 * log2(M) * EbN0_lin); 
    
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

    if EbN0_dB(idx) == 6
        z_constellation = z_ech;
    end
    
    % Décision et demapping
    I_dec = sign(real(z_ech)); I_dec(I_dec == 0) = 1;
    Q_dec = sign(imag(z_ech)); Q_dec(Q_dec == 0) = 1;
    bits_rec = reshape([(I_dec + 1)/2; (Q_dec + 1)/2], 1, []);
    
    TEB_sim_bb(idx) = sum(bits(1:length(bits_rec)) ~= bits_rec) / length(bits_rec);
end

%% Tracé de la constellation (à Eb/N0 = 6 dB)
figure('Name', 'Etape 2 - Constellation QPSK');
scatter(real(z_constellation),imag(z_constellation) , 5 , 'filled'); grid on; axis equal;
title('Constellation QPSK en sortie d''échantillonnage (E_b/N_0 = 6 dB)');
xlabel('Voie en phase (I)'); ylabel('Voie en quadrature (Q)');

%% Comparaison des TEB : Passe-bande vs Équivalent Passe-bas
figure('Name', 'Etape 2 - Comparaison TEB');
semilogy(EbN0_dB, TEB_sim, 'bo-', 'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, TEB_sim_bb, 'gx--', 'LineWidth', 1.5, 'MarkerSize', 8);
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

M = [4, 8, 16];  % Ordres : 4-ASK, 8-PSK, 16-QAM

Rs = Rb ./ log2(M); % Débits symboles : [3000, 2000, 1500] bauds
Ns = Fs ./ Rs;      % Facteurs de suréchantillonnage : [4, 6, 8]


