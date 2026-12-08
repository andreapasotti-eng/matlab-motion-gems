function [threshold_index, threshold_value, max_distance] = triangleThreshold(signal_y, signal_x, plot_results)
%triangleThreshold Implementa il metodo Triangle Threshold su un segnale.
%
%   [threshold_index, threshold_value, max_distance] = triangleThreshold(signal_y)
%   calcola la soglia per il segnale signal_y. Si assume che le coordinate x
%   siano gli indici 1, 2, 3, ...
%
%   [threshold_index, threshold_value, max_distance] = triangleThreshold(signal_y, signal_x)
%   usa le coordinate x specificate in signal_x. signal_x e signal_y devono
%   avere la stessa lunghezza.
%
%   [threshold_index, threshold_value, max_distance] = triangleThreshold(..., plot_results)
%   Se plot_results è true, genera un grafico che illustra il metodo.
%
% Input:
%   signal_y     - Vettore contenente i valori y del segnale (es. conteggi istogramma).
%   signal_x     - (Opzionale) Vettore contenente i valori x corrispondenti.
%                  Se non fornito, si usano gli indici 1:length(signal_y).
%   plot_results - (Opzionale) Booleano, true per mostrare il grafico (default: false).
%
% Output:
%   threshold_index - Indice nel vettore signal_y corrispondente alla soglia trovata.
%   threshold_value - Valore x corrispondente alla soglia trovata.
%   max_distance    - Massima distanza perpendicolare trovata.

% --- Gestione Input ---
if nargin < 1 || isempty(signal_y)
    error('Input signal_y richiesto.');
end
if ~isvector(signal_y)
    error('signal_y deve essere un vettore.');
end
n_points = length(signal_y);
if n_points < 2
    error('Il segnale deve avere almeno 2 punti.');
end

% Assicura che signal_y sia un vettore colonna per coerenza
signal_y = signal_y(:);

if nargin < 2 || isempty(signal_x)
    signal_x = (1:n_points)'; % Usa indici se non fornito
else
    signal_x = signal_x(:); % Assicura sia vettore colonna
    if length(signal_x) ~= n_points
        error('signal_x e signal_y devono avere la stessa lunghezza.');
    end
end

if nargin < 3
    plot_results = false; % Default: non plottare
end

% --- Trova punti iniziali e finali ---
% Spesso si usano il primo e l'ultimo bin *non nulli* o il picco,
% ma qui usiamo semplicemente il primo e l'ultimo punto del segnale fornito.
x1 = signal_x(1);
y1 = signal_y(1);
x2 = signal_x(end);
y2 = signal_y(end);

% --- Calcola parametri della linea retta (Ax + By + C = 0) ---
% La linea passa per (x1, y1) e (x2, y2)
A = y2 - y1;
B = x1 - x2;
C = -A * x1 - B * y1; % Oppure C = y1*x2 - y2*x1

% --- Calcola distanza perpendicolare per ogni punto ---
% Distanza punto (xp, yp) da linea Ax + By + C = 0 è: |A*xp + B*yp + C| / sqrt(A^2 + B^2)
denominatore = sqrt(A^2 + B^2);

if denominatore == 0
    % Caso degenere: punti iniziale e finale coincidono
    warning('I punti iniziale e finale del segnale coincidono. Impossibile calcolare la linea.');
    threshold_index = 1; % O un altro valore di default sensato
    threshold_value = signal_x(1);
    max_distance = 0;
    return;
end

distances = zeros(n_points, 1);
for i = 1:n_points
    xp = signal_x(i);
    yp = signal_y(i);
    distances(i) = abs(A * xp + B * yp + C) / denominatore;
end

% --- Trova la massima distanza e l'indice corrispondente ---
[max_distance, threshold_index] = max(distances);
threshold_value = signal_x(threshold_index); % Il valore X della soglia
threshold_y_coord = signal_y(threshold_index); % Il valore Y corrispondente sulla curva

% --- Visualizzazione (Opzionale) ---
if plot_results
    figure;
    hold on;

    % 1. Plotta il segnale originale
    plot(signal_x, signal_y, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Segnale Originale');

    % 2. Plotta la linea iniziale (da inizio a fine)
    plot([x1, x2], [y1, y2], 'r--', 'LineWidth', 1, 'DisplayName', 'Linea Base (Inizio-Fine)');

    % 3. Evidenzia il punto di massima distanza sulla curva
    plot(threshold_value, threshold_y_coord, 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g', 'DisplayName', 'Punto Max Distanza (Soglia)');

    % 4. Disegna la linea perpendicolare (opzionale, ma utile per capire)
    % Trova il punto sulla linea base più vicino al punto di soglia (proiezione)
    % Parametro t per la proiezione: t = dot(P0-P1, P2-P1) / |P2-P1|^2
    P0 = [threshold_value, threshold_y_coord];
    P1 = [x1, y1];
    P2 = [x2, y2];
    V = P2 - P1; % Vettore direttore della linea base
    W = P0 - P1;
    t = dot(W, V) / dot(V, V);
    % Punto proiettato sulla linea base
    Proj_point = P1 + t * V;
    % Plotta il segmento perpendicolare
    plot([P0(1), Proj_point(1)], [P0(2), Proj_point(2)], 'k:', 'LineWidth', 1, 'DisplayName', 'Distanza Massima');

    % Aggiunte al grafico
    title('Metodo Triangle Threshold');
    xlabel('Valore X (es. Livello di Grigio / Indice)');
    ylabel('Valore Y (es. Conteggio / Ampiezza)');
    legend('show', 'Location', 'best');
    grid on;
    hold off;

    fprintf('Indice della soglia: %d\n', threshold_index);
    fprintf('Valore X della soglia: %.2f\n', threshold_value);
    fprintf('Massima distanza perpendicolare: %.2f\n', max_distance);
    fprintf('Valore Y sulla curva al punto di soglia: %.2f\n', threshold_y_coord);

end

end % Fine funzione


% --- Esempio di utilizzo ---

% % 1. Creare un segnale di esempio (simula un istogramma con un picco)
% x_values = 0:255;
% y_signal = zeros(size(x_values));
% % Aggiungi un picco gaussiano
% peak_center = 150;
% peak_std_dev = 30;
% peak_amplitude = 100;
% y_signal = peak_amplitude * exp(-(x_values - peak_center).^2 / (2 * peak_std_dev^2));
% % Aggiungi un po' di rumore e una base
% y_signal = y_signal + 10 + 5 * rand(size(x_values));
% y_signal(1:50) = y_signal(1:50) * 0.5; % Riduci un po' l'inizio
% 
% % Puoi anche usare un istogramma reale da un'immagine:
% % img = imread('cameraman.tif'); % Carica un'immagine di esempio
% % [counts, binLocations] = imhist(img);
% % signal_y = counts;
% % signal_x = binLocations; % Usa i centri dei bin come valori x
% 
% % 2. Chiamare la funzione
% [idx, val, dist] = triangleThreshold(y_signal, x_values, true); % Passa true per plottare

% 3. Mostrare i risultati principali (già fatto nel plot se true)
% disp(['Indice della soglia trovato: ', num2str(idx)]);
% disp(['Valore X della soglia trovato: ', num2str(val)]);
% disp(['Massima distanza trovata: ', num2str(dist)]);