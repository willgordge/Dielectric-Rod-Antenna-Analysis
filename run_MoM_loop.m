% run_MoM.m  — generalized profile selection

% inputs
f0   = 10e9;
c0   = 299792458;
k0   = 2*pi*f0/c0;
eps_r = 2.1;

lambda0 = c0/f0;

L  = 4*lambda0;
N  = 400;
dz = L/N;
zc = ((1:N)-0.5)*dz;          % disk centers

a0   = 7.5e-3;                  % feed radius
a_tip= 1.5e-3;                   % tip radius (for many profiles)


% ----------------------------
% Loop over profiles to run
% ----------------------------
profiles = ["linear","exponential","ripple","halfcos","raisedcos"];  % add/remove as needed
for profile = profiles
    fprintf('\n=== Running profile: %s ===\n', profile);

    % --- choose params for this profile ---
    switch profile
        case "uniform"
            p = struct('aL', a0);

        case "linear"
            p = struct('aL', a_tip);  % end radius

        case "exponential"
            p = struct('aL', a_tip);  % end radius

        case "piecewise3"
            % 3-piece profile over (0..0.2L),(0.2L..0.9L),(0.9L..L), continuous
            p = struct('aMid', 10e-3, 'z1_frac', 0.2, 'z2_frac', 0.9, 'aEnd', 5e-3);

        case "ripple"
            % sinusoidal ripple between amax=a0 and amin=a_tip with 'cycles'
            p = struct('cycles', 3, 'aMin', a_tip, 'aMax', a0, 'phase', 0);

        case "halfcos"
            % half-cosine from a0 to a_tip over 0..L
            p = struct('aL', a_tip);

        case "raisedcos"
            % flat to z1 then half-cosine to L
            p = struct('z1_frac', 0.2, 'aL', a_tip);

        otherwise
            warning('Unknown profile "%s". Skipping.', profile);
            continue;
    end

    try
        % --- build radii and solve ---
        a_fun = build_profile(profile, L, a0, p);
        a     = a_fun(zc);

        [Z, P] = build_Zmn(k0, eps_r, zc, a, dz);
        V      = build_Vm(k0, eps_r, a0, zc, false);
        A      = Z \ V;

        % --- averaged envelope for heatmap (nonnegative) ---
        A_avg = averageEnvelope(A, 30, true, 'shrink');  % (A, w, use_rms, endpoints)

        % --- export plots (filenames tagged by profile) ---
        A_mag_phase(true, profile + "_magphase.svg");
        rod_heatmap(zc, a, A_avg, 'Filename', profile + "_heatmap.svg");

        fprintf('Completed: %s\n', profile);

    catch ME
        warning('Profile "%s" failed: %s', profile, ME.message);
        % continue to next profile
    end
end
