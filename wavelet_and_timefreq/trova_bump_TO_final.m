function [picco_val, picco_t, t_inizio, t_fine, area] = trova_bump_TO_final(t, y, t_TO)
% TROVA_BUMP_TO  Identifica il bump di energia attorno al Toe-Off ed estrae
%                picco, estremi temporali e area integrata (senza baseline).
%
% INPUT:
%   t    : vettore tempi (o indici)
%   y    : segnale di energia (sempre >= 0)
%   t_TO : istante di Toe-Off (nello stesso riferimento di t)
%
% OUTPUT:
%   picco_val : valore del picco del bump
%   picco_t   : istante del picco
%   t_inizio  : istante di inizio bump
%   t_fine    : istante di fine bump
%   area      : integrale di y nel segmento [t_inizio, t_fine]
%               (area assoluta, sempre >= 0 se y >= 0)

    [~, idx_TO] = min(abs(t - t_TO));

    % --- SOGLIA ADATTIVA ---
    noise_level = prctile(y, 5);
    soglia = max(noise_level * 2, 0.02 * max(y));

    % --- FINESTRA DI RICERCA INIZIALE (larga, solo per trovare il bump) ---
    max_dist_iniziale = 25;
    idx_fine_ricerca = min(length(y), idx_TO + max_dist_iniziale);

    % --- TROVA IL MINIMO ATTORNO AL TO ---
    finestra_min = round(0.10 * length(y));
    idx_left_search = max(1, idx_TO - finestra_min);
    idx_right_search = min(length(y), idx_TO + finestra_min);
    seg_attorno = y(idx_left_search:idx_right_search);
    [~, idx_min_rel] = min(seg_attorno);
    idx_valley = idx_left_search + idx_min_rel - 1;

    % --- CERCA REGIONE SOPRA SOGLIA dopo il minimo ---
    idx_start_bump = idx_valley;
    y_ricerca = y(idx_start_bump:idx_fine_ricerca);
    sopra = y_ricerca > soglia;
    d = diff([0; sopra(:); 0]);
    starts = find(d == 1);
    ends = find(d == -1) - 1;

    if isempty(starts)
        warning('Nessun bump trovato');
        picco_val = NaN; picco_t = NaN;
        t_inizio = NaN; t_fine = NaN; area = NaN;
        return
    end

    idx_inizio = idx_start_bump + starts(1) - 1;
    idx_fine   = idx_start_bump + ends(1) - 1;

    % Estendi bordo sinistro al minimo reale
    idx_left = idx_inizio;
    while idx_left > 2 && y(idx_left-1) <= y(idx_left)
        idx_left = idx_left - 1;
    end
    idx_inizio = max(idx_left, idx_valley);
    idx_inizio = max(idx_inizio, idx_TO);  % non prima di TO
    t_inizio   = t(idx_inizio);

    % --- PICCO nella regione ---
    seg_y = y(idx_inizio:idx_fine);
    seg_t = t(idx_inizio:idx_fine);

    if length(seg_y) < 3
        % Regione troppo piccola: nessun bump reale
        warning('Bump troppo piccolo (< 3 campioni)');
        picco_val = NaN; picco_t = NaN;
        t_inizio = NaN; t_fine = NaN; area = NaN;
        return
    end

    [max_val, idx_max_rel] = max(seg_y);
    [pks_int, locs_int, ~, proms_int] = findpeaks(seg_y);

    if length(pks_int) > 1
        soglia_interna = 0.15 * max_val;
        validi = pks_int > soglia_interna;
        pks_int  = pks_int(validi);
        locs_int = locs_int(validi);
        proms_int = proms_int(validi);
    end

    if length(pks_int) > 1
        [~, idx_best] = max(proms_int);
        picco_val = pks_int(idx_best);
        picco_t   = seg_t(locs_int(idx_best));
    elseif length(pks_int) == 1
        picco_val = pks_int(1);
        picco_t   = seg_t(locs_int(1));
    else
        picco_val = max_val;
        picco_t   = seg_t(idx_max_rel);
    end

    % --- BORDO DESTRO: ora che hai picco_t, limita da lì ---
    [~, idx_picco_global] = min(abs(t - picco_t));
    max_dist_post_picco = 20;
    idx_limite_dx = min(length(y), idx_picco_global + max_dist_post_picco);

    idx_right = idx_fine;
    while idx_right < min(idx_limite_dx, length(y)-1) && y(idx_right+1) <= y(idx_right)
        idx_right = idx_right + 1;
    end
    idx_fine = idx_right;
    t_fine   = t(idx_fine);

    % --- AREA (raw signal integral without baseline subtraction) ---
    seg_y = y(idx_inizio:idx_fine);
    seg_t = t(idx_inizio:idx_fine);
    area  = trapz(seg_t, seg_y);

end