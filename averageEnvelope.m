function A_avg = averageEnvelope(A, w, use_rms, endpoints)
%AVERAGEENVELOPE Compute the averaged (envelope) magnitude of a vector.
%
%   A_avg = AVERAGEENVELOPE(A) computes the moving RMS average of |A| 
%   using a default window size of 15 samples.
%
%   A_avg = AVERAGEENVELOPE(A, w) specifies the window length.
%
%   A_avg = AVERAGEENVELOPE(A, w, use_rms) controls averaging type:
%       use_rms = true  → RMS average (default)
%       use_rms = false → simple mean of |A|
%
%   A_avg = AVERAGEENVELOPE(A, w, use_rms, endpoints) specifies how to
%   handle the window endpoints, as per MOVMEAN:
%       'shrink' (default) | 'discard' | 'fill'
%
%   Example:
%       A_avg = averageEnvelope(A, 25, true);
%
%   See also: MOVMEAN, ABS, SQRT.

    % --- Default argument handling ---
    if nargin < 2 || isempty(w)
        w = 15;
    end
    if nargin < 3 || isempty(use_rms)
        use_rms = true;
    end
    if nargin < 4 || isempty(endpoints)
        endpoints = 'shrink';
    end

    % --- Ensure magnitude ---
    A_mag = abs(A);

    % --- Averaging operation ---
    if use_rms
        % RMS envelope (averaging power)
        A_avg = sqrt(movmean(A_mag.^2, w, 'Endpoints', endpoints));
    else
        % Simple mean of magnitude
        A_avg = movmean(A_mag, w, 'Endpoints', endpoints);
    end
end
