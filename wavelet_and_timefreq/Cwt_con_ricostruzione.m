function x_reconstructed = Cwt_con_ricostruzione(Signal, f1, f2, fs)
%CWT_CON_RICOSTRUZIONE Band-pass time-frequency filtering via analytic Morlet CWT.
%   X_RECONSTRUCTED = CWT_CON_RICOSTRUZIONE(SIGNAL, F1, F2, FS) computes the
%   Continuous Wavelet Transform ('amor' analytic Morlet wavelet) at sampling rate FS,
%   zeros coefficients outside [F1, F2] Hz, and reconstructs the band-limited
%   time-domain waveform via ICWT.

    [wt, f] = cwt(Signal, 'amor', fs);
    idx = (f >= f1) & (f <= f2);
    wt_filtered = wt;
    wt_filtered(~idx, :) = 0;
    x_reconstructed = icwt(wt_filtered, 'amor');
end
