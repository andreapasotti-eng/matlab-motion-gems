function [s_filt, v, a, Fu, PS] = damico_ferrigno_filter_2(signal, Fs, P, SF, k, handle_nan)
% DAMICO_FERRIGNO_FILTER - Smoothing and differentiation of noisy data
%
% Implementation of the algorithm from:
% D'Amico, M. and Ferrigno, G. (1990) "Technique for the evaluation of 
% derivatives from noisy biomechanical displacement data using a model-based 
% bandwidth-selection procedure"
%
% Inputs:
%   signal     - Input signal (column vector)
%   Fs         - Sampling frequency (Hz)
%   P          - AR model order (default: 15)
%   SF         - Sharpening factor (default: 2)
%   k          - SNR threshold at bandwidth (default: 50)
%   handle_nan - Method to handle NaN: 'interpolate', 'remove', or 'error' (default: 'interpolate')
%
% Outputs:
%   s_filt - Filtered signal
%   v      - First derivative (velocity)
%   a      - Second derivative (acceleration)
%   Fu     - Estimated useful bandwidth (Hz)
%   PS     - Power spectrum estimate
%
% Example:
%   [s_filt, v, a, Fu] = damico_ferrigno_filter(noisy_signal, 100);
%   [s_filt, v, a, Fu] = damico_ferrigno_filter(signal_with_nan, 100, 15, 2, 50, 'interpolate');

% Set default parameters
if nargin < 3 || isempty(P), P = 15; end
if nargin < 4 || isempty(SF), SF = 2; end
if nargin < 5 || isempty(k), k = 50; end
if nargin < 6 || isempty(handle_nan), handle_nan = 'interpolate'; end

% Ensure signal is column vector
signal = signal(:);
N_original = length(signal);
Ts = 1/Fs;

%% Handle NaN values
[signal_clean, nan_mask, was_modified] = handle_nan_values(signal, handle_nan);

if was_modified
    fprintf('NaN handling: %d/%d samples were NaN (%.1f%%)\n', ...
        sum(nan_mask), N_original, 100*sum(nan_mask)/N_original);
end

N = length(signal_clean);

if N < 2*P
    error('Signal too short after NaN removal (N=%d, need N > 2*P=%d)', N, 2*P);
end

%% Step 1: Signal Modelling (Modified Covariance AR Method)
[ar_params_fb, ar_params_f, ar_params_b] = modified_covariance_ar(signal_clean, P);

%% Step 2: Power Spectrum Density Estimation
[PS, freq] = ar_power_spectrum(ar_params_fb, Fs, N);

%% Step 3: Bandwidth Evaluation
Fu = estimate_bandwidth(PS, freq, Fs, k);
fprintf('Estimated useful bandwidth Fu = %.2f Hz (%.1f%% of Nyquist)\n', ...
    Fu, 100*Fu/(Fs/2));

%% Step 4: Signal Extrapolation
n_extend = ceil(SF * Fs / (2 * Fu));
signal_ext = extrapolate_signal(signal_clean, ar_params_f, ar_params_b, n_extend);

%% Step 5: Signal Transformation (FFT)
N_ext = length(signal_ext);
N_fft = 2^nextpow2(N_ext);
S_fft = fft(signal_ext, N_fft);

%% Step 6: Filtering
% Design filter
Nf = (2 * floor(Fs/(2*Fu)) + 1) * SF;
H = design_fir_filter(Nf, Fu, Fs, N_fft);

% Apply raised cosine modification if needed
if Fs/Fu > 10
    H = apply_raised_cosine(H, N_fft);
end

% Filter in frequency domain
S_filt_fft = S_fft .* H;

%% Step 7: Generate Derivatives
freq_vec = (0:N_fft-1)' * Fs / N_fft;
freq_vec(freq_vec > Fs/2) = freq_vec(freq_vec > Fs/2) - Fs;

% First derivative (multiply by jω)
omega = 2 * pi * freq_vec;
V_fft = S_filt_fft .* (1i * omega);

% Second derivative (multiply by -ω²)
A_fft = S_filt_fft .* (-omega.^2);

%% Step 8: Inverse Transformation
s_filt_ext = real(ifft(S_filt_fft));
v_ext = real(ifft(V_fft));
a_ext = real(ifft(A_fft));

% Remove extrapolated portions
s_filt_clean = s_filt_ext(n_extend+1:n_extend+N);
v_clean = v_ext(n_extend+1:n_extend+N);
a_clean = a_ext(n_extend+1:n_extend+N);

%% Restore NaN positions if signal was modified
if was_modified && strcmp(handle_nan, 'interpolate')
    s_filt = restore_nan_positions(s_filt_clean, nan_mask, N_original);
    v = restore_nan_positions(v_clean, nan_mask, N_original);
    a = restore_nan_positions(a_clean, nan_mask, N_original);
else
    s_filt = s_filt_clean;
    v = v_clean;
    a = a_clean;
end

end

%% NaN Handling Functions

function [signal_clean, nan_mask, was_modified] = handle_nan_values(signal, method)
% Handle NaN values in signal
nan_mask = isnan(signal);
was_modified = any(nan_mask);

if ~was_modified
    signal_clean = signal;
    return;
end

switch lower(method)
    case 'error'
        error('Signal contains %d NaN values. Use handle_nan="interpolate" or "remove"', sum(nan_mask));
        
    case 'remove'
        % Remove NaN values (changes signal length)
        signal_clean = signal(~nan_mask);
        fprintf('Removed %d NaN values. New length: %d\n', sum(nan_mask), length(signal_clean));
        
    case 'interpolate'
        % Interpolate NaN values
        signal_clean = interpolate_nan(signal);
        fprintf('Interpolated %d NaN values\n', sum(nan_mask));
        
    otherwise
        error('Unknown NaN handling method: %s. Use "interpolate", "remove", or "error"', method);
end
end

function signal_interp = interpolate_nan(signal)
% Interpolate NaN values using linear or spline interpolation
n = length(signal);
nan_mask = isnan(signal);

% If all NaN, cannot interpolate
if all(nan_mask)
    error('Signal is entirely NaN');
end

% If leading or trailing NaNs, use nearest neighbor first
if nan_mask(1)
    first_valid = find(~nan_mask, 1, 'first');
    signal(1:first_valid-1) = signal(first_valid);
end
if nan_mask(end)
    last_valid = find(~nan_mask, 1, 'last');
    signal(last_valid+1:end) = signal(last_valid);
end

% Update nan_mask
nan_mask = isnan(signal);

if ~any(nan_mask)
    signal_interp = signal;
    return;
end

% Interpolate remaining NaNs
valid_idx = find(~nan_mask);
nan_idx = find(nan_mask);

% Check for gaps
gap_sizes = diff([0; valid_idx; n+1]) - 1;
max_gap = max(gap_sizes);

if max_gap > 10
    warning('Large gap of %d samples detected. Interpolation may be inaccurate.', max_gap);
end

% Use pchip (shape-preserving) or linear interpolation
if length(valid_idx) > 3
    signal_interp = signal;
    signal_interp(nan_idx) = interp1(valid_idx, signal(valid_idx), nan_idx, 'pchip');
else
    % Too few points for pchip, use linear
    signal_interp = signal;
    signal_interp(nan_idx) = interp1(valid_idx, signal(valid_idx), nan_idx, 'linear');
end
end

function signal_restored = restore_nan_positions(signal_clean, nan_mask, N_original)
% Restore NaN positions after processing (optional)
signal_restored = NaN(N_original, 1);
signal_restored(~nan_mask) = signal_clean;
end

%% Analysis function for NaN patterns
function analyze_nan_pattern(signal)
% Analyze NaN distribution in signal
fprintf('\n=== NaN PATTERN ANALYSIS ===\n');
fprintf('Total samples: %d\n', length(signal));

nan_mask = isnan(signal);
n_nan = sum(nan_mask);
fprintf('NaN samples: %d (%.1f%%)\n', n_nan, 100*n_nan/length(signal));

if n_nan == 0
    fprintf('No NaN values detected.\n');
    return;
end

% Find NaN segments
nan_diff = diff([0; nan_mask; 0]);
nan_starts = find(nan_diff == 1);
nan_ends = find(nan_diff == -1) - 1;

n_segments = length(nan_starts);
segment_lengths = nan_ends - nan_starts + 1;

fprintf('\nNaN segments: %d\n', n_segments);
fprintf('  Min gap: %d samples\n', min(segment_lengths));
fprintf('  Max gap: %d samples\n', max(segment_lengths));
fprintf('  Mean gap: %.1f samples\n', mean(segment_lengths));
fprintf('  Median gap: %.1f samples\n', median(segment_lengths));

% Show first few segments
fprintf('\nFirst NaN segments:\n');
for i = 1:min(5, n_segments)
    fprintf('  Segment %d: samples %d-%d (length %d)\n', ...
        i, nan_starts(i), nan_ends(i), segment_lengths(i));
end

% Leading/trailing NaNs
if nan_mask(1)
    first_valid = find(~nan_mask, 1, 'first');
    fprintf('\n[WARN] Leading NaNs: %d samples\n', first_valid-1);
end
if nan_mask(end)
    last_valid = find(~nan_mask, 1, 'last');
    fprintf('[WARN] Trailing NaNs: %d samples\n', length(signal)-last_valid);
end

fprintf('============================\n\n');
end

%% Supporting Functions

function [A_fb, A_f, A_b] = modified_covariance_ar(s, P)
% Modified Covariance AR parameter estimation with robustness checks
N = length(s);

% Check for valid input
if any(isnan(s)) || any(isinf(s))
    error('Signal contains NaN or Inf values');
end

% Check if signal has sufficient variation
if std(s) < 1e-10
    warning('Signal has very low variation. Using simple model.');
    A_fb = [1; zeros(P, 1)];
    A_f = A_fb;
    A_b = A_fb;
    return;
end

% Adjust P if necessary
if P >= N/2
    P_new = floor(N/3);
    warning('AR order P=%d too high for N=%d samples. Reducing to P=%d', P, N, P_new);
    P = P_new;
end

% Normalize signal to improve numerical conditioning
s_mean = mean(s);
s_std = std(s);
s_norm = (s - s_mean) / s_std;

% Build the covariance matrices
Rpf = zeros(P+1, P+1);
Rpb = zeros(P+1, P+1);

% Forward covariance
for i = 0:P
    for j = 0:P
        Rpf(i+1, j+1) = sum(s_norm(P-i+1:N-i) .* s_norm(P-j+1:N-j));
    end
end

% Backward covariance
for i = 0:P
    for j = 0:P
        Rpb(i+1, j+1) = sum(s_norm(i+1:N-P+i) .* s_norm(j+1:N-P+j));
    end
end

% Total covariance
Rp = Rpf + Rpb;

% Add Tikhonov regularization to improve conditioning
lambda = 1e-6 * trace(Rp(2:end, 2:end)) / P;

% Solve for forward-backward parameters with regularization
Rp_reg = Rp(2:end, 2:end) + lambda * eye(P);
rcond_fb = rcond(Rp_reg);

if rcond_fb < 1e-10 || isnan(rcond_fb)
    warning('Matrix poorly conditioned (rcond=%.2e). Using stronger regularization.', rcond_fb);
    lambda = 1e-3 * trace(Rp(2:end, 2:end)) / P;
    Rp_reg = Rp(2:end, 2:end) + lambda * eye(P);
end

A_fb = -Rp_reg \ Rp(2:end, 1);
A_fb = [1; A_fb];

% Solve for forward parameters
Rpf_reg = Rpf(2:end, 2:end) + lambda * eye(P);
A_f = -Rpf_reg \ Rpf(2:end, 1);
A_f = [1; A_f];

% Solve for backward parameters
Rpb_reg = Rpb(2:end, 2:end) + lambda * eye(P);
A_b = -Rpb_reg \ Rpb(2:end, 1);
A_b = [1; A_b];

% Check stability of AR model (poles inside unit circle)
poles_fb = roots(A_fb);
if any(abs(poles_fb) >= 1)
    warning('%d poles outside unit circle. Model may be unstable.', sum(abs(poles_fb) >= 1));
end
end

function [PS, freq] = ar_power_spectrum(A, Fs, N_points)
% Compute AR power spectrum
P = length(A) - 1;
N_fft = 2^nextpow2(max(1024, N_points));
freq = (0:N_fft-1)' * Fs / N_fft;

% Compute H(z) on unit circle
z = exp(1i * 2 * pi * freq / Fs);
H = zeros(N_fft, 1);

for n = 1:N_fft
    denom = 0;
    for k = 0:P
        denom = denom + A(k+1) * z(n)^(-k);
    end
    H(n) = 1 / abs(denom)^2;
end

PS = H;
end

function Fu = estimate_bandwidth(PS, freq, Fs, k)
% Estimate useful bandwidth based on SNR threshold
% Noise estimation from high-frequency region (0.8*Fs/2 to Fs/2)
idx_noise_start = find(freq >= 0.8*Fs/2, 1);
idx_noise_end = find(freq >= Fs/2, 1);

if isempty(idx_noise_end)
    idx_noise_end = length(PS);
end

N_est = mean(PS(idx_noise_start:idx_noise_end));

% Find frequency where PS(Fu) = k * N
threshold = k * N_est;

% Search from low to high frequencies
idx_Fu = find(PS(2:end) < threshold, 1);

if isempty(idx_Fu)
    Fu = Fs/4; % Default to 25% of sampling rate
else
    Fu = freq(idx_Fu);
end

% Apply constraint: Fu <= 0.4 * Fs
Fu = min(Fu, 0.4 * Fs);
end

function s_ext = extrapolate_signal(s, A_f, A_b, n_extend)
% Extrapolate signal using AR parameters
P = length(A_f) - 1;
N = length(s);

% Backward extrapolation
s_back = zeros(n_extend, 1);
s_temp = [s_back; s];

for n = 1:n_extend
    idx = n_extend - n + 1;
    pred = 0;
    for k = 1:P
        if idx + k <= length(s_temp)
            pred = pred - A_b(k+1) * s_temp(idx + k);
        end
    end
    s_temp(idx) = pred;
end

% Forward extrapolation
s_fwd = zeros(n_extend, 1);
s_temp2 = [s_temp; s_fwd];

for n = 1:n_extend
    idx = N + n_extend + n;
    pred = 0;
    for k = 1:P
        if idx - k >= 1
            pred = pred - A_f(k+1) * s_temp2(idx - k);
        end
    end
    s_temp2(idx) = pred;
end

s_ext = s_temp2;
end

function H = design_fir_filter(Nf, Fu, Fs, N_fft)
% Design FIR filter using Hamming window
% Create ideal lowpass filter impulse response
n = -(Nf-1)/2:(Nf-1)/2;
h_ideal = 2 * Fu / Fs * sinc(2 * Fu * n / Fs);

% Apply Hamming window
hamming_win = 0.54 - 0.46 * cos(2*pi*(0:Nf-1)/(Nf-1));
h = h_ideal .* hamming_win;

% FFT of filter
H = fft(h, N_fft);
H = abs(H); % Linear phase, take magnitude
end

function H = apply_raised_cosine(H, N_fft)
% Apply raised cosine modification to reduce sidelobes
freq_norm = (0:N_fft-1)' / N_fft;
raised_cos = 0.5 + 0.5 * cos(2*pi*freq_norm);
H = H .* raised_cos;
end

%% Diagnostic function
function diagnose_signal(signal, Fs, P)
% Diagnose potential issues with signal for AR modeling
if nargin < 3, P = 15; end

fprintf('\n=== SIGNAL DIAGNOSTICS ===\n');
fprintf('Number of samples: %d\n', length(signal));
fprintf('AR order P: %d\n', P);
fprintf('Ratio N/P: %.2f (should be > 3, ideally > 5)\n', length(signal)/P);
fprintf('\nSignal statistics:\n');
fprintf('  Mean: %.6f\n', mean(signal));
fprintf('  Std: %.6e\n', std(signal));
fprintf('  Min: %.6f\n', min(signal));
fprintf('  Max: %.6f\n', max(signal));
fprintf('  Range: %.6e\n', range(signal));
fprintf('  Has NaN: %d\n', any(isnan(signal)));
fprintf('  Has Inf: %d\n', any(isinf(signal)));

% Recommend P
P_rec = floor(length(signal) / 5);
if P > P_rec
    fprintf('\n[WARN] P=%d may be too high. Try P=%d or lower.\n', P, P_rec);
end

if std(signal) < 1e-8
    fprintf('\n[WARN] Signal has very low variation.\n');
end

% Test with different P values
fprintf('\nTesting different P values:\n');
P_test = [5, 10, 15, 20, min(25, floor(length(signal)/3))];
P_test = unique(P_test(P_test < length(signal)/2));

for p = P_test
    try
        [~, ~, ~] = modified_covariance_ar(signal, p);
        fprintf('  P=%2d: [OK]\n', p);
    catch ME
        fprintf('  P=%2d: [FAIL] (%s)\n', p, ME.message);
    end
end
fprintf('=========================\n\n');
end

%% Test function
function test_damico_filter()
% Test with synthetic data
fprintf('Testing D''Amico-Ferrigno filter...\n\n');

% Generate test signal: polynomial with noise
Fs = 50;
t = (0:1/Fs:2)';
N = length(t);

% True signal: s(t) = 5t²(1-t/6)
s_true = 5 * t.^2 .* (1 - t/6);
v_true = 5 * (2*t - t.^2/2);
a_true = 5 * (2 - t);

% Add noise
noise_std = 0.001;
s_noisy = s_true + noise_std * randn(size(s_true));

% Apply filter
[s_filt, v, a, Fu, PS] = damico_ferrigno_filter(s_noisy, Fs);

% Plot results
figure('Position', [100 100 1200 800]);

subplot(3,2,1);
plot(t, s_noisy, '.', 'MarkerSize', 4); hold on;
plot(t, s_filt, 'r-', 'LineWidth', 2);
plot(t, s_true, 'k--', 'LineWidth', 1);
xlabel('Time (s)'); ylabel('Position');
legend('Noisy', 'Filtered', 'True');
title('Signal');
grid on;

subplot(3,2,3);
plot(t, v, 'r-', 'LineWidth', 2); hold on;
plot(t, v_true, 'k--', 'LineWidth', 1);
xlabel('Time (s)'); ylabel('Velocity');
legend('Estimated', 'True');
title('First Derivative');
grid on;

subplot(3,2,5);
plot(t, a, 'r-', 'LineWidth', 2); hold on;
plot(t, a_true, 'k--', 'LineWidth', 1);
xlabel('Time (s)'); ylabel('Acceleration');
legend('Estimated', 'True');
title('Second Derivative');
grid on;

subplot(3,2,[2,4,6]);
freq = linspace(0, Fs/2, length(PS)/2);
semilogy(freq, PS(1:length(freq)), 'b-', 'LineWidth', 2);
hold on;
xline(Fu, 'r--', 'LineWidth', 2);
xlabel('Frequency (Hz)'); ylabel('Power Spectrum');
title(sprintf('Power Spectrum (Fu = %.2f Hz)', Fu));
legend('PS estimate', 'Bandwidth Fu');
grid on;

% Compute errors
rmse_s = sqrt(mean((s_filt - s_true).^2));
rmse_v = sqrt(mean((v - v_true).^2));
rmse_a = sqrt(mean((a - a_true).^2));

fprintf('RMSE - Position: %.6f\n', rmse_s);
fprintf('RMSE - Velocity: %.6f\n', rmse_v);
fprintf('RMSE - Acceleration: %.6f\n', rmse_a);
fprintf('Estimated bandwidth Fu: %.2f Hz\n', Fu);
end