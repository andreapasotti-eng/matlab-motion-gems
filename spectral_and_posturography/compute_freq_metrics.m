function metrics = compute_freq_metrics(sig, Fs)
% COMPUTE_FREQ_METRICS - Calcola metriche frequenziali da un segnale posturografico
%   sig : vettore segnale (es. ML_seg o AP_seg)
%   Fs  : frequenza di campionamento [Hz]
%
% Output (struct) - terminologia:
%   P90, P95, P99    : frequenza [Hz] a cui il cumulato della PSD raggiunge 90/95/99%
%   Pow_0_05         : potenza in banda 0-0.5 Hz   (integrale PSD)
%   Pow_0_1          : potenza in banda 0-1 Hz
%   Pow_20_60        : potenza in banda 20-60 Hz
%   MeanPSD_0_05     : PSD media in banda 0-0.5 Hz (= Pow / range_Hz)
%   MeanPSD_0_1      : PSD media in banda 0-1 Hz
%   MeanPSD_20_60    : PSD media in banda 20-60 Hz
%
% NB: "potenza" e non "energia" -- pwelch restituisce PSD [unit^2/Hz],
%     l'integrale su una banda e' potenza in banda, non energia.

    % --- PSD via Welch (default MATLAB, come da scelta) ---
    [pxx, f] = pwelch(sig, [], [], [], Fs);

    % --- Frequenze a 90/95/99% della potenza cumulata ---
    total_power = trapz(f, pxx);
    cumulative_power = cumtrapz(f, pxx) / total_power;

    metrics.P90 = f(find(cumulative_power >= 0.90, 1, 'first'));
    metrics.P95 = f(find(cumulative_power >= 0.95, 1, 'first'));
    metrics.P99 = f(find(cumulative_power >= 0.99, 1, 'first'));

    % --- Potenza in bande tramite integrazione della PSD ---
    metrics.Pow_0_05  = band_power(f, pxx, 0,   0.5);
    metrics.Pow_0_1   = band_power(f, pxx, 0,   1.0);
    metrics.Pow_20_60 = band_power(f, pxx, 20,  60);

    % --- PSD media in banda = potenza / larghezza banda ---
    metrics.MeanPSD_0_05  = metrics.Pow_0_05  / (0.5 - 0);
    metrics.MeanPSD_0_1   = metrics.Pow_0_1   / (1.0 - 0);
    metrics.MeanPSD_20_60 = metrics.Pow_20_60 / (60  - 20);

     if metrics.Pow_20_60 > 0
        metrics.Ratio_0_1_vs_20_60  = metrics.Pow_0_1  / metrics.Pow_20_60;
        metrics.Ratio_0_05_vs_20_60 = metrics.Pow_0_05 / metrics.Pow_20_60;
    else
        metrics.Ratio_0_1_vs_20_60  = NaN;
        metrics.Ratio_0_05_vs_20_60 = NaN;
    end
end


function P = band_power(f, pxx, f_lo, f_hi)
% Integra la PSD tra f_lo e f_hi usando trapz sui bin entro la banda.
% NB: non interpola sui bordi -- con risoluzione ~0.1 Hz e' accettabile,
%     ma per bande strette (0-0.5 Hz) l'errore di quantizzazione conta.
    mask = (f >= f_lo) & (f <= f_hi);
    if nnz(mask) < 2
        warning('band_power:tooFewBins', ...
            'Banda [%g, %g] Hz contiene meno di 2 bin. Risultato inaffidabile.', ...
            f_lo, f_hi);
        P = NaN;
        return
    end
    P = trapz(f(mask), pxx(mask));
end