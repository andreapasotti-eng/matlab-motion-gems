function [InizioFine] = DetectAndLocateTurns_robust(Signal)
% Rileva e localizza l'inizio e la fine dei giri in un segnale di giroscopio.
% Questa versione è robusta e gestisce correttamente i giri che si trovano
% all'inizio o alla fine del segnale, evitando errori di indicizzazione.

%% 1. Preprocessing e Calcolo della Posizione Angolare
% -------------------------------------------------------------------------
% Rimuove il DC offset, filtra il segnale di velocità angolare e lo integra
% per ottenere la posizione angolare.

Segnale=Signal-mean(Signal);

fs=128; % Frequenza di campionamento
try
fc_preproc = 5; % Frequenza di taglio per il primo filtro
[B,A] = butter(5,fc_preproc/(fs/2)); 
Segnale = filtfilt(B,A,Segnale);
catch

    fprintf("Troppo corto per filtro.\n")
    InizioFine = [];
    return;

end



% Integrazione della velocità angolare per ottenere la posizione
Position = cumsum(Segnale)./fs;

%% 2. Prima Rilevazione dei Giri (Metodo "Delta Y")
% -------------------------------------------------------------------------
% Identifica le regioni di interesse (aree con alta probabilità di giro)
% calcolando la variazione massima di posizione angolare in una finestra mobile.

window_duration_sec = 2.0;
window_samples = round(window_duration_sec * fs);
n_points = length(Position);

% Calcola la variazione di posizione in una finestra mobile
delta_y_signal = zeros(1, n_points);
for i = 1 : n_points - window_samples
    Segnale_temp = Position(i:i + window_samples);
    delta_y_signal(i) = max(Segnale_temp) - min(Segnale_temp);
end

% Conversione in gradi e preparazione per findpeaks
Delta = rad2deg(delta_y_signal - mean(delta_y_signal));
Delta(Delta < 0) = 0; % Imposta a zero i valori negativi

% Trova i picchi nel segnale Delta, che corrispondono ai giri
try
[Pks,LocsPks] = findpeaks(Delta, 'MinPeakHeight', 80, 'MinPeakDistance', window_samples, 'MinPeakProminence', 80);
catch
    Pks=[];
end

% Se non vengono trovati giri, termina la funzione
if isempty(Pks)
    fprintf("Non sono stati trovati giri.\n")
    InizioFine = [];
    return;
end

% Stima della posizione centrale approssimativa di ogni giro
PosizioniApprossimative = LocsPks + round(window_samples/2);

%% 3. Definizione Sicura delle Aree di Ricerca
% -------------------------------------------------------------------------
% Definisce un'area di ricerca attorno a ogni giro rilevato, assicurandosi
% che gli indici non escano dai limiti del segnale. QUESTA È LA CORREZIONE CHIAVE.

SearchRadius = 200; % Raggio di ricerca in campioni (es. 200)
n_signal = length(Segnale);

% Calcola i limiti delle aree di ricerca in modo sicuro
AreeRicerca = zeros(length(PosizioniApprossimative), 2);
AreeRicerca(:,1) = max(1, PosizioniApprossimative - SearchRadius); % Non può essere < 1
AreeRicerca(:,2) = min(n_signal, PosizioniApprossimative + SearchRadius); % Non può essere > n_signal

%% 4. Raffinamento della Posizione dei Picchi
% -------------------------------------------------------------------------
% All'interno di ogni area di ricerca, trova il picco di velocità angolare
% per localizzare con precisione il centro del giro.

% Applica un filtro più forte per trovare un picco di velocità pulito
fc_peak = 3;
[B,A] = butter(5, fc_peak/(fs/2)); 
Segnale2 = filtfilt(B,A,Segnale);

posPicchi_assoluti = zeros(size(AreeRicerca,1), 1);

for i=1:size(AreeRicerca,1)
    % Estrai la porzione di segnale nell'area di ricerca sicura
    start_idx = AreeRicerca(i,1);
    end_idx = AreeRicerca(i,2);
    Segnale_area = Segnale2(start_idx:end_idx);

    % Trova il picco di velocità angolare (in valore assoluto)
    [~, posPicchi_relativo] = max(abs(Segnale_area));

    % Converte l'indice relativo del picco in indice assoluto
    posPicchi_assoluti(i) = start_idx + posPicchi_relativo - 1;
end

InizioFine = zeros(size(AreeRicerca,1), 2);
n_signal = length(Segnale2);
SearchRadius = 200; % Assicurati che questo valore sia lo stesso usato sopra

fc_peak = 1;
[B,A] = butter(5, fc_peak/(fs/2)); 
Segnale3 = filtfilt(B,A,Segnale);
for ii=1:size(posPicchi_assoluti,1)
    
    % Definisci l'area di ricerca ideale (potenzialmente fuori dai limiti)
    picco_centrale = posPicchi_assoluti(ii);
    ideal_start = picco_centrale - SearchRadius;
    ideal_end = picco_centrale + SearchRadius;

    % Caso 1: Giro incompleto all'inizio del segnale
    if ideal_start < 1
        fprintf('Giro %d: Rilevato come incompleto all''inizio.\n', ii);
        
        % L'inizio è fissato al primo campione.
        InizioFine(ii, 1) = 1;

        % L'area di ricerca va dall'inizio del segnale fino a dopo il picco.
        start_idx = 1;
        end_idx = min(n_signal, picco_centrale + SearchRadius);
        
        SegnTagl = Segnale3(start_idx:end_idx);
        posPicchi_relativo = picco_centrale - start_idx + 1;
        
        if Segnale2(picco_centrale) < 0, SegnTagl = -SegnTagl; end
        
        % Usiamo lo sweep solo per trovare la fine.
        SweepResult_rel = HorizontalSweep(SegnTagl, posPicchi_relativo, 0);
        InizioFine(ii, 2) = start_idx + SweepResult_rel(2) - 1; % Prendiamo solo l'indice di fine

    % Caso 2: Giro incompleto alla fine del segnale
    elseif ideal_end > n_signal
        fprintf('Giro %d: Rilevato come incompleto alla fine.\n', ii);

        % La fine è fissata all'ultimo campione.
        InizioFine(ii, 2) = n_signal;

        % L'area di ricerca va da prima del picco fino alla fine del segnale.
        start_idx = max(1, picco_centrale - SearchRadius);
        end_idx = n_signal;
        
        SegnTagl = Segnale3(start_idx:end_idx);
        posPicchi_relativo = picco_centrale - start_idx + 1;
        
        if Segnale2(picco_centrale) < 0, SegnTagl = -SegnTagl; end

        % Usiamo lo sweep solo per trovare l'inizio.
        SweepResult_rel = HorizontalSweep(SegnTagl, posPicchi_relativo, 0);
        InizioFine(ii, 1) = start_idx + SweepResult_rel(1) - 1; % Prendiamo solo l'indice di inizio

        InizioFine(ii, 1) = start_idx + SweepResult_rel(1) - 1;
    % Caso 3: Giro completo (caso standard)
    else
        fprintf('Giro %d: Rilevato come completo.\n', ii);

        % Usa la logica robusta standard perché il giro è al sicuro.
        start_idx = AreeRicerca(ii,1);
        end_idx = AreeRicerca(ii,2);
        
        SegnTagl = Segnale3(start_idx:end_idx);
        posPicchi_relativo = picco_centrale - start_idx + 1;

        if Segnale2(picco_centrale) < 0, SegnTagl = -SegnTagl; end

        SweepResult_rel = HorizontalSweep(SegnTagl, posPicchi_relativo, 0);

        InizioFine(ii, :) = SweepResult_rel + start_idx - 1;
    end
end

% Assicura che gli indici finali siano comunque validi (ulteriore sicurezza)
InizioFine(InizioFine < 1) = 1;
InizioFine(InizioFine > n_signal) = n_signal;

end

% NOTA: si assume l'esistenza di una funzione 'HorizontalSweep'. 
% function [risultato] = HorizontalSweep(segnale, pos_picco, soglia)
%     % ... logica per trovare inizio e fine del picco ...
%     % es. partendo da pos_picco, si muove a sx e dx finché il segnale 
%     % scende sotto una certa soglia.
% end