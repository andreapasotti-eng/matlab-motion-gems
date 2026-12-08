function results = find_coherence_rois(imu, P, fs, heel_strikes, varargin)
% FIND_COHERENCE_ROIS Identifica ROI tempo-frequenza di accoppiamento
%   tra segnale IMU e potenza articolare, analizzando CICLO PER CICLO.
%
%   Pensata per il caso: IMU continuo su N passi, ma P valida solo su un
%   sottoinsieme (passi sulla pedana di forza). Lo script:
%     1) identifica automaticamente quali cicli hanno P valida
%     2) calcola CWT/XWT/WTC su ciascun ciclo valido separatamente
%     3) normalizza temporalmente ogni ciclo a 0-100%
%     4) media le mappe tempo-frequenza tra cicli
%     5) identifica ROI sulla mappa media
%
%   Segue Grinsted, Moore & Jevrejeva (2004), NPG 11, 561-566.
%
%   INPUT
%     imu          : vettore segnale inerziale (intero file)
%     P            : vettore potenza (0 fuori dalla pedana)
%     fs           : frequenza di campionamento [Hz]
%     heel_strikes : indici heel strike di TUTTI i passi
%
%   OPZIONALI
%     'FreqLimits'     : [fmin fmax] Hz, default [1 40]
%                        (>1 Hz: cicli brevi = risoluzione limitata sotto)
%     'NumSurrogates'  : default 500
%     'CoherenceThr'   : soglia WTC per ROI, default 0.6
%     'MinROIArea'     : area minima [pixel], default 20
%     'VoicesPerOct'   : default 12
%     'PValidThresh'   : frazione minima di campioni non-zero nel ciclo
%                        per considerarlo valido, default 0.3
%     'Side'           : 'all' | 'right' | 'left' (se heel_strikes alterna
%                        i lati, filtra. Default 'all')
%     'Plot'           : true/false, default true

% ---------- Parse input ----------
p = inputParser;
addParameter(p,'FreqLimits',[1 40]);
addParameter(p,'NumSurrogates',500);
addParameter(p,'CoherenceThr',0.6);
addParameter(p,'MinROIArea',20);
addParameter(p,'VoicesPerOct',12);
addParameter(p,'PValidThresh',0.3);
addParameter(p,'Side','all');
addParameter(p,'Plot',true);
parse(p,varargin{:});
opt = p.Results;

imu = imu(:);
P   = P(:);

% ---------- 1. Identifica i cicli validi (con P non-zero) ----------
n_total = length(heel_strikes) - 1;
valid_cycles = false(n_total,1);
p_coverage   = zeros(n_total,1);

for c = 1:n_total
    i1 = heel_strikes(c);
    i2 = heel_strikes(c+1) - 1;
    p_coverage(c) = mean(abs(P(i1:i2)) > 1e-6);
    valid_cycles(c) = p_coverage(c) > opt.PValidThresh;
end

% Filtro lato (se heel_strikes alterna dx/sx, qui assumo ordine temporale)
if ~strcmp(opt.Side,'all')
    % Semplice: dispari = primo lato, pari = secondo lato
    % (da adattare se hai un vettore esplicito dei lati)
    side_idx = 1:n_total;
    switch opt.Side
        case 'right', valid_cycles = valid_cycles & mod(side_idx',2)==1;
        case 'left',  valid_cycles = valid_cycles & mod(side_idx',2)==0;
    end
end

valid_idx = find(valid_cycles);
n_valid   = length(valid_idx);
fprintf('Cicli totali: %d, con P valida: %d (%.0f%% copertura media)\n', ...
    n_total, n_valid, 100*mean(p_coverage(valid_idx)));

if n_valid < 3
    error('Meno di 3 cicli validi. Non si puo'' mediare. Controlla heel_strikes e P.');
end
if n_valid < 6
    warning('Solo %d cicli validi. Statistica debole, interpreta con cautela.', n_valid);
end

% ---------- 2. Lunghezza tipica di un ciclo e setup filterbank ----------
% Uso la lunghezza massima dei cicli validi per dimensionare la CWT
cycle_lengths = diff(heel_strikes);
max_len = max(cycle_lengths(valid_idx));
% Aggiungo padding per ridurre effetti di bordo: ~50% da ciascun lato
pad = round(0.5 * max_len);
N_cwt = max_len + 2*pad;

fb = cwtfilterbank('SignalLength', N_cwt, ...
                   'SamplingFrequency', fs, ...
                   'VoicesPerOctave', opt.VoicesPerOct, ...
                   'Wavelet','amor');
[~, freq_all] = wt(fb, zeros(N_cwt,1));  % solo per recuperare le frequenze
f_mask = freq_all >= opt.FreqLimits(1) & freq_all <= opt.FreqLimits(2);
freq   = freq_all(f_mask);
period = 1./freq;
scales = period * fs;
nf     = length(freq);

% ---------- 3. Loop sui cicli validi: CWT, XWT, WTC ----------
n_bins = 101;
wcoh_cyc = nan(nf, n_bins, n_valid);
xwt_cyc  = nan(nf, n_bins, n_valid);
ph_cyc   = nan(nf, n_bins, n_valid);
sig_wtc_cyc = false(nf, n_bins, n_valid);
sig_xwt_cyc = false(nf, n_bins, n_valid);

fprintf('Analisi %d cicli validi...\n', n_valid);
for cc = 1:n_valid
    c = valid_idx(cc);
    i1 = heel_strikes(c);
    i2 = heel_strikes(c+1) - 1;
    
    % Estraggo il ciclo con padding (IMU ai lati, P messa a zero dove manca)
    ip1 = max(1, i1 - pad);
    ip2 = min(length(imu), i2 + pad);
    
    imu_seg = imu(ip1:ip2);
    P_seg   = P(ip1:ip2);
    
    % Pad a lunghezza fissa N_cwt (per usare lo stesso filterbank)
    imu_pad = zero_pad_center(imu_seg, N_cwt);
    P_pad   = zero_pad_center(P_seg,   N_cwt);
    
    % Detrend e standardizzazione
    imu_pad = detrend(imu_pad);
    P_pad   = detrend(P_pad);
    sd_imu = std(imu_pad); if sd_imu>0, imu_pad = imu_pad/sd_imu; end
    sd_P   = std(P_pad);   if sd_P>0,   P_pad   = P_pad/sd_P;     end
    
    % CWT
    wt1 = wt(fb, imu_pad);  wt1 = wt1(f_mask,:);
    wt2 = wt(fb, P_pad);    wt2 = wt2(f_mask,:);
    
    % XWT e WTC
    xwt = wt1 .* conj(wt2);
    xwt_power = abs(xwt);
    [wcoh, wcs] = wavelet_coherence_manual(wt1, wt2, scales, 1/fs);
    
    % Surrogati PER QUESTO CICLO (soglia locale di significativita')
    wcoh_surr = zeros(nf, opt.NumSurrogates);
    xwt_surr  = zeros(nf, opt.NumSurrogates);
    for k = 1:opt.NumSurrogates
        P_surr = phase_randomize(P_pad);
        wt2_s  = wt(fb, P_surr);  wt2_s = wt2_s(f_mask,:);
        xwt_s  = abs(wt1 .* conj(wt2_s));
        xwt_surr(:,k) = max(xwt_s, [], 2);
        wcoh_s = wavelet_coherence_manual(wt1, wt2_s, scales, 1/fs);
        wcoh_surr(:,k) = max(wcoh_s, [], 2);
    end
    thr_w = prctile(wcoh_surr, 95, 2);
    thr_x = prctile(xwt_surr,  95, 2);
    sig_w = wcoh      > thr_w;
    sig_x = xwt_power > thr_x;
    
    % Estraggo solo la parte corrispondente al ciclo effettivo (senza padding)
    pad_offset = floor((N_cwt - length(imu_seg))/2);
    % Posizione del ciclo dentro imu_seg
    cyc_start_in_seg = i1 - ip1 + 1;       % 1-based dentro imu_seg
    cyc_end_in_seg   = i2 - ip1 + 1;
    % Posizione del ciclo dentro imu_pad (con pad_offset)
    cs = cyc_start_in_seg + pad_offset;
    ce = cyc_end_in_seg   + pad_offset;
    
    seg_w = wcoh(:,       cs:ce);
    seg_x = xwt_power(:,  cs:ce);
    seg_p = angle(wcs(:,  cs:ce));
    seg_sw = sig_w(:,     cs:ce);
    seg_sx = sig_x(:,     cs:ce);
    
    % Tieni solo punti significativi congiunti
    sig_joint = seg_sw & seg_sx;
    seg_w(~sig_joint) = NaN;
    seg_x(~sig_joint) = NaN;
    seg_p(~sig_joint) = NaN;
    
    % Resampling a 101 bin
    old_t = linspace(0,100,size(seg_w,2));
    new_t = linspace(0,100,n_bins);
    for fi = 1:nf
        wcoh_cyc(fi,:,cc) = interp1(old_t, seg_w(fi,:), new_t);
        xwt_cyc(fi,:,cc)  = interp1(old_t, seg_x(fi,:), new_t);
        ph_cyc(fi,:,cc)   = interp1(old_t, seg_p(fi,:), new_t);
        sig_wtc_cyc(fi,:,cc) = interp1(old_t, double(seg_sw(fi,:)), new_t, 'nearest') > 0.5;
        sig_xwt_cyc(fi,:,cc) = interp1(old_t, double(seg_sx(fi,:)), new_t, 'nearest') > 0.5;
    end
    
    if mod(cc,2)==0 || cc==n_valid
        fprintf('  ciclo %d/%d\n', cc, n_valid);
    end
end

% ---------- 4. Media tra cicli ----------
wcoh_mean  = mean(wcoh_cyc, 3, 'omitnan');
xwt_mean   = mean(xwt_cyc,  3, 'omitnan');
phase_mean = angle(mean(exp(1i*ph_cyc), 3, 'omitnan'));

% Una ROI e' considerata "consistente" se significativa in ALMENO il 50% dei cicli
consistency = mean(sig_wtc_cyc & sig_xwt_cyc, 3);
consistent_mask = consistency >= 0.5;

% ---------- 5. Identificazione ROI ----------
roi_bin = (wcoh_mean > opt.CoherenceThr) & consistent_mask;
roi_bin(isnan(wcoh_mean)) = false;

CC = bwconncomp(roi_bin);
stats = regionprops(CC, 'Area', 'PixelIdxList');
stats = stats([stats.Area] >= opt.MinROIArea);

phase_axis = linspace(0,100,n_bins);
rois = struct([]);
for r = 1:length(stats)
    idx = stats(r).PixelIdxList;
    [fi, pi_] = ind2sub(size(wcoh_mean), idx);
    rois(r).freq_range  = [min(freq(fi)),  max(freq(fi))];
    rois(r).cycle_range = [min(phase_axis(pi_)), max(phase_axis(pi_))];
    rois(r).mean_coh    = mean(wcoh_mean(idx), 'omitnan');
    rois(r).mean_xwt    = mean(xwt_mean(idx),  'omitnan');
    rois(r).mean_phase  = angle(mean(exp(1i*phase_mean(idx)), 'omitnan'));
    rois(r).consistency = mean(consistency(idx));
    rois(r).area        = stats(r).Area;
    mask = false(size(wcoh_mean));
    mask(idx) = true;
    rois(r).mask = mask;
end
if ~isempty(rois)
    [~,ord] = sort([rois.mean_coh], 'descend');
    rois = rois(ord);
end

% ---------- 6. Output ----------
results.wcoh_mean    = wcoh_mean;
results.xwt_mean     = xwt_mean;
results.phase_mean   = phase_mean;
results.consistency  = consistency;
results.freq_axis    = freq;
results.phase_axis   = phase_axis;
results.rois         = rois;
results.n_valid      = n_valid;
results.valid_idx    = valid_idx;

% ---------- 7. Plot ----------
if opt.Plot
    figure('Color','w','Position',[80 80 1200 700]);
    
    subplot(2,2,1);
    imagesc(phase_axis, freq, wcoh_mean);
    axis xy; set(gca,'YScale','log');
    xlabel('% ciclo del passo'); ylabel('Frequenza [Hz]');
    title(sprintf('WTC media (N=%d cicli validi)', n_valid));
    c1 = colorbar; c1.Label.String = 'Coherence';
    caxis([0 1]);
    hold on;
    for r = 1:length(rois)
        contour(phase_axis, freq, rois(r).mask, [0.5 0.5], 'w', 'LineWidth',2);
        text(mean(rois(r).cycle_range), mean(rois(r).freq_range), ...
             sprintf('R%d',r), 'Color','w', 'FontWeight','bold', ...
             'HorizontalAlignment','center');
    end
    hold off;
    
    subplot(2,2,2);
    imagesc(phase_axis, freq, log10(xwt_mean+eps));
    axis xy; set(gca,'YScale','log');
    xlabel('% ciclo del passo'); ylabel('Frequenza [Hz]');
    title('|XWT| media (log10)');
    colorbar;
    
    subplot(2,2,3);
    imagesc(phase_axis, freq, consistency);
    axis xy; set(gca,'YScale','log');
    xlabel('% ciclo del passo'); ylabel('Frequenza [Hz]');
    title('Consistenza (% cicli in cui sig. XWT+WTC)');
    colorbar; caxis([0 1]);
    
    subplot(2,2,4);
    imagesc(phase_axis, freq, wcoh_mean);
    axis xy; set(gca,'YScale','log');
    xlabel('% ciclo del passo'); ylabel('Frequenza [Hz]');
    title('Fase relativa (frecce)');
    colorbar;
    hold on;
    step_p = 10; step_f = max(1, round(nf/12));
    [PP, FF] = meshgrid(phase_axis(1:step_p:end), freq(1:step_f:end));
    UU = cos(phase_mean(1:step_f:end, 1:step_p:end));
    VV = sin(phase_mean(1:step_f:end, 1:step_p:end));
    quiver(PP, FF, UU, VV, 0.5, 'k', 'LineWidth',1);
    hold off;
    
    fprintf('\n=== ROI (N=%d cicli, %% consistenza) ===\n', n_valid);
    fprintf('%-4s %-16s %-16s %-10s %-10s %-12s %-10s %-6s\n', ...
        'ID','Freq [Hz]','Ciclo [%]','Coh.med','|XWT|med','Fase [rad]','Consist.','Area');
    for r = 1:length(rois)
        fprintf('R%-3d %5.2f - %6.2f   %5.1f - %6.1f   %6.3f    %7.3f    %+6.2f       %.2f       %5d\n', ...
            r, rois(r).freq_range(1), rois(r).freq_range(2), ...
            rois(r).cycle_range(1), rois(r).cycle_range(2), ...
            rois(r).mean_coh, rois(r).mean_xwt, rois(r).mean_phase, ...
            rois(r).consistency, rois(r).area);
    end
end

end

% =========================================================================
function y = zero_pad_center(x, N)
    y = zeros(N,1);
    L = length(x);
    if L >= N
        y = x(1:N);
    else
        off = floor((N-L)/2);
        y(off+1:off+L) = x;
    end
end

% =========================================================================
function [wcoh, wcs] = wavelet_coherence_manual(W1, W2, scales, dt)
    S11 = smooth_TW(abs(W1).^2,     scales, dt);
    S22 = smooth_TW(abs(W2).^2,     scales, dt);
    S12 = smooth_TW(W1 .* conj(W2), scales, dt);
    wcoh = abs(S12).^2 ./ (S11 .* S22 + eps);
    wcs  = S12;
end

function Ss = smooth_TW(W, scales, dt)
    [ns, nt] = size(W);
    Ss = zeros(size(W));
    for k = 1:ns
        sigma = scales(k)/dt;
        L = max(3, 2*ceil(sigma)+1);
        L = min(L, nt);
        x = (-floor(L/2):floor(L/2));
        g = exp(-(x.^2)/(2*sigma^2));
        g = g / sum(g);
        Ss(k,:) = conv(W(k,:), g, 'same');
    end
    dlog = mean(abs(diff(log2(scales))));
    nw   = max(1, round(0.6/dlog));
    if nw > 1
        Ss = movmean(Ss, nw, 1);
    end
end

% =========================================================================
function xs = phase_randomize(x)
    x = x(:);
    N = length(x);
    X = fft(x);
    half = floor(N/2);
    idx = 2:half;
    rand_ph = 2*pi*rand(length(idx),1) - pi;
    ph = angle(X);
    ph(idx)     = rand_ph;
    ph(N-idx+2) = -rand_ph;
    if mod(N,2)==0
        ph(half+1) = 0;
    end
    xs = real(ifft(abs(X).*exp(1i*ph)));
end