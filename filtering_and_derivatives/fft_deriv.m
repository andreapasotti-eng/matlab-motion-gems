function [d1, d2] = fft_deriv(x, Fs)
% FFT_DERIV Computes the 1st and 2nd derivatives of a signal in the frequency domain.
%
%   [d1, d2] = fft_deriv(x, Fs)
%
%   Inputs:
%       x  - Input signal (vector)
%       Fs - Sampling frequency (Hz)
%
%   Outputs:
%       d1 - First derivative (dx/dt)
%       d2 - Second derivative (d2x/dt2)
%
%   Method:
%       d/dt <-> j*omega
%       d2/dt2 <-> -omega^2

    % 1. Input Validation and Formatting
    % Ensure x is a column vector for calculation
    isRow = isrow(x);
    if isRow
        x = x(:);
    end
    
    N = length(x);
    
    % 2. FFT Transform
    X = fft(x);
    
    % 3. Construct Angular Frequency Vector (Omega)
    % The vector must match FFT order: [0, positive, Nyquist, negative]
    if mod(N, 2) == 0
        % Even length
        k = [0 : N/2 - 1, -N/2 : -1]';
    else
        % Odd length
        k = [0 : (N-1)/2, -(N-1)/2 : -1]';
    end
    
    % Convert bin index to angular frequency
    % omega = 2 * pi * f
    % f = k * (Fs / N)
    omega = 2 * pi * k * (Fs / N);
    
    % 4. Calculate Derivatives in Frequency Domain
    
    % --- First Derivative ---
    % Operation: Multiply by j*omega
    D1_spec = (1i * omega) .* X;
    
    % Nyquist Treatment (Only for Even N):
    % At the Nyquist frequency, the component must be real for the time signal
    % to be real. However, multiplying by 'j' makes it imaginary.
    % We zero it out to preserve real signal integrity.
    if mod(N, 2) == 0
        D1_spec(N/2 + 1) = 0; 
    end
    
    % --- Second Derivative ---
    % Operation: Multiply by (j*omega)^2 = -omega^2
    D2_spec = -(omega.^2) .* X;
    
    % Note: For the 2nd derivative, the Nyquist component becomes 
    % real * real = real, so explicit zeroing is not strictly required 
    % for symmetry, but it is often safer for noise suppression.
    % We will leave it as is to remain mathematically strict.
    
    % 5. Inverse Transform (IFFT)
    % Take real part to suppress floating-point imaginary roundoff
    if exist('OCTAVE_VERSION', 'builtin')
        d1 = real(ifft(D1_spec));
        d2 = real(ifft(D2_spec));
    else
        d1 = ifft(D1_spec, 'symmetric');
        d2 = ifft(D2_spec, 'symmetric');
    end
    
    % 6. Restore Orientation
    if isRow
        d1 = d1.';
        d2 = d2.';
    end

end