function [D_mat, A_mat, energy_D, energy_A, avg_energy_D, avg_energy_A] = Wavelet_extract(Signal, fs, numLevels, wname)
%WAVELET_EXTRACT Multi-level DWT decomposition and instantaneous/smoothed band energies.
%   [D_MAT, A_MAT, ENERGY_D, ENERGY_A, AVG_ENERGY_D, AVG_ENERGY_A] = WAVELET_EXTRACT(SIGNAL)
%   trims leading/trailing NaNs, performs an 8-level discrete wavelet decomposition
%   ('coif5' at default fs = 128 Hz), reconstructs detail/approximation signals at
%   every level, and computes instantaneous squared energy plus 0.3 s moving-average energy.
%
%   [...] = WAVELET_EXTRACT(SIGNAL, FS, NUMLEVELS, WNAME) overrides defaults
%   (fs = 128, numLevels = 8, wname = 'coif5').

    if nargin < 2 || isempty(fs), fs = 128; end
    if nargin < 3 || isempty(numLevels), numLevels = 8; end
    if nargin < 4 || isempty(wname), wname = 'coif5'; end

    idxStart = find(~isnan(Signal), 1, 'first');
    idxEnd = find(~isnan(Signal), 1, 'last');
    if isempty(idxStart)
        error('Wavelet_extract:AllNaN', 'Input signal contains only NaNs.');
    end
    s = Signal(idxStart:idxEnd);

    [c, l] = wavedec(s, numLevels, wname);

    D_mat = zeros(length(s), numLevels);
    A_mat = zeros(length(s), numLevels);
    for i = 1:numLevels
        D_mat(:, i) = wrcoef('d', c, l, wname, i);
        A_mat(:, i) = wrcoef('a', c, l, wname, i);
    end

    energy_D = D_mat.^2;
    energy_A = A_mat.^2;

    windowSize = max(1, round(0.3 * fs));
    avg_energy_D = movmean(energy_D, windowSize, 1);
    avg_energy_A = movmean(energy_A, windowSize, 1);
end
