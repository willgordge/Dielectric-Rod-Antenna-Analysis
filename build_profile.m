function a_fun = build_profile(profile, L, a0, params)
% MAKE_TAPER_PROFILE  Returns a function handle a_fun(z) per selected profile.
% profile: "linear"|"exponential"|"piecewise3"|"ripple"|"halfcos"|"raisedcos"|"custom_interp"
% L, a0: rod length and feed radius
% params: struct with profile-specific fields (see switch cases)

arguments
    profile (1,1) string
    L (1,1) double {mustBePositive}
    a0 (1,1) double {mustBePositive}
    params struct = struct()
end

switch lower(profile)

case "uniform"
    aL = mustfield(params,'aL');
    a_fun = @(z) a0 + (aL - a0) .* (z./L);

case "linear"
    % a(z) = a0 + (aL-a0)*(z/L)
    aL = mustfield(params,'aL');
    a_fun = @(z) a0 + (aL - a0) .* (z./L);

case "exponential"
    % a(z) = a0 * exp( ln(aL/a0) * (z/L) )
    aL = mustfield(params,'aL');
    a_fun = @(z) a0 .* exp( log(aL./a0) .* (z./L) );
    
case "stepped"
    % Piecewise-constant radius with 2 or 3 sections.
    % Provide either params.z_mm (mm) OR params.z_frac (fractions of L).
    if isfield(params,'z_mm')
        zB = 1e-3 * params.z_mm(:).';      % convert to metres
    elseif isfield(params,'z_frac')
        zB = L * params.z_frac(:).';
    else
        error('stepped: provide breakpoints via params.z_mm or params.z_frac.');
    end
    if any(zB <= 0) || any(zB >= L) || any(diff(zB) <= 0)
        error('stepped: breakpoints must be strictly increasing in (0, L).');
    end
    aVals = mustfield(params,'a');         % [a1 a2] or [a1 a2 a3]
    if numel(aVals) ~= numel(zB)+1 || numel(aVals) < 2 || numel(aVals) > 3
        error('stepped: length(a) must be numel(z_breakpoints)+1 (2 or 3 sections).');
    end
    % 2 sections: z<z1 -> a1; z>=z1 -> a2
    % 3 sections: z<z1 -> a1; z1<=z<z2 -> a2; z>=z2 -> a3
    if numel(aVals) == 2
        z1 = zB(1); a1 = aVals(1); a2 = aVals(2);
        a_fun = @(z) (z>=0 & z<z1).*a1 + (z>=z1 & z<=L).*a2;
    else
        z1 = zB(1); z2 = zB(2);
        a1 = aVals(1); a2 = aVals(2); a3 = aVals(3);
        a_fun = @(z) (z>=0 & z<z1).*a1 + (z>=z1 & z<z2).*a2 + (z>=z2 & z<=L).*a3;
    end

case "piecewise3"
    % Three-section profile by absolute lengths (mm)
    % [0..L1]: linear from a0 to aConst
    % [L1..L1+L2]: constant aConst
    % [L1+L2..L]: linear from aConst to aEnd (if L3>0), else stays aConst

    aConst = mustfield(params,'aConst');   % constant-section radius [m]
    aEnd   = mustfield(params,'aEnd');     % terminal radius [m]
    L1_mm  = mustfield(params,'L1_mm');    % feed taper length [mm]
    L2_mm  = mustfield(params,'L2_mm');    % constant section length [mm]
    L3_mm  = mustfield(params,'L3_mm');
    
    
    %if isfield(params,'L3_mm')
    %    L3_mm = params.L3_mm;
    %    L_total_mm = L * 1e3;
    %    if abs((L1_mm + L2_mm + L3_mm) - L_total_mm) > 1e-6
    %        error('piecewise3: L1_mm + L2_mm + L3_mm must equal total length L = %.3f mm.', L_total_mm);
    %    end
    %else
    %    L3_mm = L*1e3 - (L1_mm + L2_mm);
    %    if L3_mm < -1e-9
    %        error('piecewise3: L1_mm + L2_mm (%.3f mm) exceed L (%.3f mm).', L1_mm + L2_mm +L3_mm, L*1e3);
    %    end
    %    % if negative within rounding, clamp to zero
    %    if L3_mm < 0, L3_mm = 0; end
    %end

    % Convert to metres and build breakpoints
    L1 = L1_mm * 1e-3;
    L2 = L2_mm * 1e-3;
    L3 = L3_mm * 1e-3;

    z1 = L1;
    z2 = L1 + L2;

    if L3 <= 0
        % No terminal taper: constant aConst to the end
        a_fun = @(z) ...
            (z>=0   & z<z1).* ( a0 + (aConst - a0) .* ((z - 0) ./ max(z1,eps)) ) + ...
            (z>=z1  & z<=L).* ( aConst );
    else
        % Three segments: linear -> constant -> linear
        a_fun = @(z) ...
            (z>=0   & z<z1).* ( a0     + (aConst - a0)    .* ((z - 0) ./ (z1 - 0)) ) + ...
            (z>=z1  & z<z2).* ( aConst )                                                + ...
            (z>=z2  & z<=L).* ( aConst + (aEnd   - aConst).* ((z - z2) ./ (L  - z2)) );
    end
case "ripple"
    % Sinusoidal ripple between aMax and aMin with N cycles and phase
    N     = mustfield(params,'cycles');
    aMin  = mustfield(params,'aMin');
    aMax  = mustfield(params,'aMax');
    phi0  = getfield_def(params,'phase',0);
    aMean = 0.5*(aMax + aMin);
    Amp   = 0.5*(aMax - aMin);
    a_fun = @(z) aMean + Amp*cos(2*pi*N*(z./L) + phi0);

case "halfcos"
    % Half-cosine from a0 to aL (smooth ends)
    aL = mustfield(params,'aL');
    a_fun = @(z) aL + (a0 - aL) * 0.5 * (1 + cos(pi*z./L));

case "raisedcos"
    % Flat to z1, then half-cosine to L
    z1f = mustfield(params,'z1_frac');
    aL  = mustfield(params,'aL');
    z1  = z1f*L;
    a_fun_seg = @(z) aL + (a0 - aL) * 0.5 * (1 + cos(pi*(z - z1)./(L - z1)));
    a_fun = @(z) ...
        (z>=0  & z<z1).*a0 + ...
        (z>=z1 & z<=L).*a_fun_seg(z);

case "custom_interp"
    % Breakpoints + interpolation ('linear'|'pchip'|'spline')
    zb = mustfield(params,'zb');
    ab = mustfield(params,'ab');
    method = getfield_def(params,'method',"linear");
    if numel(zb)~=numel(ab)
        error('custom_interp: zb and ab must have the same length.');
    end
    if any(diff(zb)<=0), error('custom_interp: zb must be strictly increasing.'); end
    if abs(zb(1))>eps || abs(zb(end)-L)>eps
        warning('custom_interp: recommend setting zb(1)=0 and zb(end)=L.');
    end
    a_fun = @(z) interp1(zb, ab, z, char(method), 'extrap');

otherwise
    error('Unknown profile "%s".', profile);
end
end

% --- helpers ---
function val = mustfield(S, name)
    if ~isfield(S, name), error('Missing params.%s', name); end
    val = S.(name);
end
function val = getfield_def(S, name, def)
    if isfield(S, name), val = S.(name); else, val = def; end
end
