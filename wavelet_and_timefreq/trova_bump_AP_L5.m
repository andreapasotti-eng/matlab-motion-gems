function [picco_val, idx_picco, idx_inizio, idx_fine, area] = trova_bump_AP_L5(y, idx_TO, margine_sx, max_samples_bump, soglia_rel_rumore, soglia_rel_persistence)
% AP schiena / V L5: bump dopo TO, possibilmente con gobbe interne.
% Picco = PRIMO picco con persistence sufficiente (non max persistence).
% Inizio = valle topologica sinistra del picco, vincolato a TO.
% Fine = primo punto dopo il picco sotto soglia di rumore (relativa al picco).
%
% INPUT:
%   y                       : segnale (vettore)
%   idx_TO                  : indice della linea rossa (TO)
%   margine_sx              : campioni a sinistra di TO da includere nell'analisi
%                             (per AP schiena tipico ~5; per V L5 metti 0)
%   max_samples_bump        : limite massimo della fine del bump dopo TO
%   soglia_rel_rumore       : default 0.2. Frazione del picco sotto cui si chiude
%                             la fine del bump.
%   soglia_rel_persistence  : default 0.1. Frazione del max(finestra) sotto cui
%                             un picco è considerato wiggle/rumore.
%
% OUTPUT (in campioni, tranne picco_val e area):
%   picco_val   : valore del picco
%   idx_picco   : indice del picco
%   idx_inizio  : indice di inizio bump
%   idx_fine    : indice di fine bump
%   area        : area netta sotto il bump (baseline lineare sottratta)

    if nargin < 5, soglia_rel_rumore = 0.2; end
    if nargin < 6, soglia_rel_persistence = 0.1; end
    
    y = y(:);
    N = length(y);

    % --- 1. FINESTRA DI ANALISI ---
    idx_a = max(1, idx_TO - margine_sx);
    idx_b = min(N, idx_TO + max_samples_bump);
    seg   = y(idx_a:idx_b);

    % --- 2. PICCO: PRIMO con persistence sufficiente ---
    [pks, locs, ~, proms] = findpeaks(seg);
    
    if isempty(pks)
        [picco_val, rel] = max(seg);
        idx_picco_local  = rel;
    else
        soglia_persistence = soglia_rel_persistence * max(seg);
        validi = proms > soglia_persistence;
        
        if any(validi)
            pks_v  = pks(validi);
            locs_v = locs(validi);
            % findpeaks restituisce in ordine di posizione → il primo è il primo
            picco_val       = pks_v(1);
            idx_picco_local = locs_v(1);
        else
            % Nessun picco prominente: fallback su max della finestra
            [picco_val, rel] = max(seg);
            idx_picco_local  = rel;
        end
    end
    idx_picco = idx_a + idx_picco_local - 1;

    % --- 3. INIZIO: valle topologica sinistra del picco, vincolata a TO ---
    idx_inizio_topo_local = sx_morte(seg, idx_picco_local);
    idx_inizio_topo       = idx_a + idx_inizio_topo_local - 1;
    idx_inizio            = max(idx_inizio_topo, idx_TO);

    % --- 4. FINE: primo punto dopo il picco sotto soglia rumore relativa ---
    soglia_fine = picco_val * soglia_rel_rumore;
    idx_fine = idx_b;  % fallback al limite della finestra
    for k = idx_picco+1 : idx_b
        if y(k) < soglia_fine
            idx_fine = k;
            break
        end
    end

    % --- 5. AREA con baseline lineare sottratta ---
    seg_y    = y(idx_inizio:idx_fine);
    baseline = linspace(y(idx_inizio), y(idx_fine), length(seg_y))';
    area     = trapz(seg_y - baseline);
end


function idx_sx = sx_morte(s, idx_peak)
% Valle di morte sinistra del picco: il minimo tra idx_peak e il primo punto
% a sinistra con valore >= s(idx_peak). Se non esiste, restituisce il minimo
% trovato fino al bordo sinistro.
    val_peak = s(idx_peak);
    min_val  = s(idx_peak);
    min_idx  = idx_peak;
    for k = idx_peak-1 : -1 : 1
        if s(k) >= val_peak
            idx_sx = min_idx;
            return
        end
        if s(k) < min_val
            min_val = s(k);
            min_idx = k;
        end
    end
    idx_sx = min_idx;
end