# MATLAB Motion Analysis Gems

Curated collection of standalone, reusable algorithms for biomechanics, wearable IMU processing, gait segmentation, time-frequency analysis, and posturography (MATLAB & GNU Octave compatible).

## Categories & Contents

- `wavelet_and_timefreq/`
  - `find_coherence_rois.m` — Cycle-by-cycle Wavelet Transform Coherence ROI extractor with surrogate testing
  - `Cwt_con_ricostruzione.m` — Analytic Morlet CWT band-pass filtering and inverse CWT reconstruction
  - `Wavelet_extract.m` — Multi-level DWT decomposition (`coif5`) with instantaneous and moving-average band energies
  - `trova_bump_AP_L5.m` — Topological persistence-filtered AP bump detector on L5 aligned to Toe-Off
  - `trova_bump_TO_final.m` — Adaptive Toe-Off energy bump detector using a 5th-percentile noise floor
- `filtering_and_derivatives/`
  - `damico_ferrigno_filter_2.m` — D'Amico & Ferrigno (1990) adaptive biomechanical filter with AR bandwidth selection and NaN handling
  - `fft_deriv.m` — Exact 1st and 2nd derivatives in the Fourier domain (`j*omega`, `-omega^2`)
- `gait_segmentation/`
  - `DetectAndLocateTurns_robust.m` — Gyroscope turn detector with DC removal, Butterworth filtering, integration, and 80 deg moving delta threshold
  - `triangleThreshold.m` — Geometric triangle thresholding maximizing perpendicular distance to the chord
- `spectral_and_posturography/`
  - `SwayArea_clean.m` — Fast PCA/chi-square COP confidence ellipse area with Mahalanobis check (cleaned refactor of standard PCA sway ellipse formulation)
  - `compute_freq_metrics.m` — Welch PSD posturographic spectral metrics

## Quick Start

```matlab
addpath(genpath(pwd));
run('examples/demo_motion_gems.m');
```

## External Dependencies

- **Wavelet Coherence Toolbox** (Grinsted et al., 2004) for `find_coherence_rois.m`
- Signal Processing / Wavelet Toolboxes (or GNU Octave Forge `signal` / `statistics` packages for `demo_motion_gems.m`)

## License

MIT License — see [LICENSE](LICENSE).
