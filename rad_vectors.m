omega = 2*pi*f0;
eps_0 = 8.8541878188e-12;
mu_0  = 4*pi*1e-7;                 % fix
eta   = sqrt(mu_0/eps_0);
% feed dispersion
P0 = solve_dispersion(k0, eps_r, a0, 260);

theta_deg = 0:1:180;
TH = deg2rad(theta_deg);
N_disks = 200;
cut = 0; % phi cut
[N, L] = build_rad_vectors(TH, cut,  a0, eps_r, P0, k0, omega, eps_0, a, dz, P, A, N_disks, zc);

r     = 1;                         % far-field radius (arbitrary scale)
phi_d = cut;                       % 0 or 90 in your script
phi   = deg2rad(phi_d);

% --- unit vectors for the chosen phi cut ---
THc = TH(:);
st = sin(THc); ct = cos(THc);
cp = cos(phi); sp = sin(phi);

rx = st*cp;    ry = st*sp;    rz = ct;       % r-hat components

% --- unpack N and L (ensure columns) ---
Nx = N(:,1); Ny = N(:,2); Nz = N(:,3);
Lx = L(:,1); Ly = L(:,2); Lz = L(:,3);       % Lz is zero in your model

% --- common factors ---
S = rx.*Nx + ry.*Ny + rz.*Nz;                % rhat · N
C = 1i*k0*exp(-1i*k0*r)/(4*pi*r);

% --- Cartesian E from E = C[ η r×(r×N) - r×L ] ---
Ex = C.*( eta*(rx.*S - Nx) - (ry.*Lz - rz.*Ly) );
Ey = C.*( eta*(ry.*S - Ny) - (rz.*Lx - rx.*Lz) );
Ez = C.*( eta*(rz.*S - Nz) - (rx.*Ly - ry.*Lx) );

% --- convert to spherical at the SAME phi cut ---
Er     = Ex.*(st*cp) + Ey.*(st*sp) + Ez.*ct;
Etheta = Ex.*(ct*cp) + Ey.*(ct*sp) - Ez.*st;
Ephi   = -Ex.*sp + Ey.*cp;

% --- sanity checks for cuts ---
% Far-field should be transverse:
fprintf('max|Er|/max|E| = %.2e\n', max(abs(Er))/max(abs([Ex;Ey;Ez])) );

if phi_d==0
    % On φ=0°, Eφ must equal Ey (numerically)
    fprintf('φ=0°: ||Ephi - Ey||_∞ = %.2e\n', max(abs(Ephi - Ey)) );
elseif phi_d==90
    % On φ=90°, Eφ must equal -Ex
    fprintf('φ=90°: ||Ephi + Ex||_∞ = %.2e\n', max(abs(Ephi + Ex)) );
end

plot_E_total(TH, Etheta, Ephi, 'Scale','dB','Normalize',true,'PhiDeg',cut);


% ----------------------- local functions -----------------------
function [N, L] = build_rad_vectors(TH, phi_deg, a0, eps_r, P0, k0, omega, eps0, a, dz, P, A, N_disks, zc)
    TH = TH(:);

    [Ny_i, Nx_i, Lx_i, Ly_i] = rad_vec_feed(TH, phi_deg, a0, eps_r, P0, k0, omega, eps0);

    [Nx_s, Ny_s, Nz_s] = rad_vec_rod (TH, phi_deg, a,  dz, P, A, k0, N_disks,   zc);

    Nx_i = Nx_i(:); Nx_s = Nx_s(:); Ny_i = Ny_i(:);  Ny_s = Ny_s(:);  Nz_s = Nz_s(:);  Lx_i = Lx_i(:); Ly_i = Ly_i(:);

    nTH = numel(TH);
    assert( all([numel(Ny_i), numel(Ny_s), numel(Nz_s), numel(Lx_i)]==nTH), ...
        'Theta-length mismatch among components.');

    % totals
    Nx = Nx_i + Nx_s;
    Ny = Ny_i + Ny_s;        % now guaranteed column; no implicit expansion
    Nz = Nz_s;               % = 0 automatically when phi=0

    % (#theta × 3)
    N = [Nx, Ny, Nz];
    L = [Lx_i, Ly_i, zeros(nTH,1)];
    plot_NL_components(TH, N, L, {'Nx','Ny','Nz','Lx','Ly'}, 'Scale','dB','Normalize',true,'PhiDeg',phi_deg);
end

function [Ny_i, Nx_i, Lx_i, Ly_i] = rad_vec_feed(TH, phi_deg, a, eps_r, P0, k0, omega, eps0)
    TH  = TH(:);
    phi = deg2rad(phi_deg);
    sTH = sin(TH);

    I1 = integrate(1, a, P0.k_rho,     k0, sTH);   % ν = kρ
    I2 = integrate(2, a, P0.alpha_rho, k0, sTH);   % ν = αρ
    I3 = integrate(3, a, P0.k_rho,     k0, sTH);   % ν = kρ
    I4 = integrate(4, a, P0.alpha_rho, k0, sTH);   % ν = αρ

    J1_kra = besselj(1, P0.k_rho*a);
    K1_ara = besselk(1, P0.alpha_rho*a);

    Nx_i = -1i*pi*omega*eps0 .* ( ...
            eps_r*(1 + P0.s1).*I3./P0.k_rho ...
          - J1_kra*(1 + P0.s0).*I4./(P0.alpha_rho*K1_ara) ) .* sin(2*phi);
    Ny_i = -1i*pi*omega*eps0 .* ( ...
            eps_r*(1 - P0.s1).*I1./P0.k_rho ...
          + J1_kra*(1 - P0.s0).*I2./(P0.alpha_rho*K1_ara) ...
          - ( eps_r*(1 + P0.s1).*I3./P0.k_rho ...
            - J1_kra*(1 + P0.s0).*I4./(P0.alpha_rho*K1_ara) ) .* cos(2*phi) );

    Lx_i =  1i*pi*P0.beta .* ( ...
            (1 - P0.s).*( I1./P0.k_rho - J1_kra.*I2./(P0.alpha_rho*K1_ara) ) ...
          - (1 + P0.s).*( I3./P0.k_rho - J1_kra.*I4./(P0.alpha_rho*K1_ara) ) .* cos(2*phi) );

    Ly_i = -1i*pi*P0.beta .* (1 + P0.s) .* ...
           ( I3./P0.k_rho - J1_kra.*I4./(P0.alpha_rho*K1_ara) ) .* sin(2*phi);
end

function [Nx_s, Ny_s, Nz_s] = rad_vec_rod(TH, phi_deg, a_vec, dz, P, A, k0, Ndisks, zc)

    if nargin < 8 || isempty(Ndisks), Ndisks = numel(A); end

    phi  = deg2rad(phi_deg);
    sTH  = sin(TH(:));            % (#θ x 1)
    cTH  = cos(TH(:));
    thSz = size(sTH);

    Ny_acc = complex(zeros(thSz));
    Nz_acc = complex(zeros(thSz));
    Nx_acc = complex(zeros(thSz));    % new accumulator

    for n = 1:1:Ndisks
        beta = P(n).beta; kp = P(n).k_rho; s = P(n).s; z = zc(n); a = a_vec(n); Ai = A(n);

        % θ-dependent integrals (column vectors)
        I1 = integrate(1, a, kp, k0, sTH);   % ν = kρ
        I3 = integrate(3, a, kp, k0, sTH);   % ν = kρ
        I5 = integrate(5, a, kp, k0, sTH);

        phase = exp(1i*(k0.*cTH - P(n).beta).*z);
        common = (beta/kp) * Ai;             % scalar per rod

        % Ny^s accumulator
        Ny_acc = Ny_acc + common .* ( (1 - s).*I1 - (1 + s).*I3.*cos(2*phi) ) .* phase;

        % Nz^s accumulator
        Nz_acc = Nz_acc + Ai .* I5 .* phase;

        % Nx^s accumulator (new)  ~ (1+s)*I3, no cos(2φ) inside
        Nx_acc = Nx_acc + common .* (1 + s).*I3 .* phase;
    end

    % Prefactors
    Nx_s =  1i*pi*dz*sin(2*phi)   .* Nx_acc;
    Ny_s =  1i*pi*dz              .* Ny_acc;
    Nz_s = -2i*pi*dz*sin(phi)     .* Nz_acc;
end

function result = integrate(which, a, nu, k0, sTH)
    switch which
        case 1  % I1: ∫_0^a J0(nu ρ) J0(k0 ρ sinθ) ρ dρ
            lo = 0;   hi = a;
            fun = @(rho) besselj(0, nu.*rho) .* besselj(0, k0.*rho.*sTH) .* rho;
        case 2  % I2: ∫_a^∞ K0(nu ρ) J0(k0 ρ sinθ) ρ dρ
            lo = a;   hi = Inf;
            fun = @(rho) besselk(0, nu.*rho) .* besselj(0, k0.*rho.*sTH) .* rho;
        case 3  % I3: ∫_0^a J2(nu ρ) J2(k0 ρ sinθ) ρ dρ
            lo = 0;   hi = a;
            fun = @(rho) besselj(2, nu.*rho) .* besselj(2, k0.*rho.*sTH) .* rho;
        case 4  % I4: ∫_a^∞ K2(nu ρ) J2(k0 ρ sinθ) ρ dρ
            lo = a;   hi = Inf;
            fun = @(rho) besselk(2, nu.*rho) .* besselj(2, k0.*rho.*sTH) .* rho;
        case 5  % I5: ∫_0^a J1(nu ρ) J1(k0 ρ sinθ) ρ dρ
            lo = 0;   hi = a;
            fun = @(rho) besselj(1, nu.*rho) .* besselj(1, k0.*rho.*sTH) .* rho;
        otherwise
            error('integrate: bad selector');
    end
    result = integral(fun, lo, hi, 'ArrayValued', true, 'RelTol',1e-8, 'AbsTol',1e-12);
end

function fig = plot_E_total(TH, Etheta, Ephi, varargin)
% Plot total far-field magnitude |E| vs θ for one φ-cut.
% TH      : theta grid (radians or degrees; row/col ok)
% Etheta  : complex, same length as TH
% Ephi    : complex, same length as TH
%
% Name-Value options:
%   'Scale'     : 'lin' (default) or 'dB'
%   'Normalize' : true/false (default true in dB, false in lin)
%   'PhiDeg'    : scalar (optional, for title)
%   'Floor'     : dB floor (default -60)

    p = inputParser;
    addParameter(p,'Scale','lin');
    addParameter(p,'Normalize',[]);
    addParameter(p,'PhiDeg',[]);
    addParameter(p,'Floor',-60);
    parse(p,varargin{:});
    opt = p.Results;

    % columnize & magnitude
    TH     = TH(:);
    Etheta = Etheta(:);
    Ephi   = Ephi(:);

    Etot = sqrt(abs(Etheta).^2 + abs(Ephi).^2);

    % radians or degrees?
    if max(TH) > 2*pi
        th_deg = TH;
    else
        th_deg = rad2deg(TH);
    end

    % normalization default
    if isempty(opt.Normalize)
        opt.Normalize = strcmpi(opt.Scale,'dB');
    end
    if opt.Normalize
        mmax = max(Etot);
        if mmax == 0, mmax = 1; end
        Etot = Etot./mmax;
    end

    % scale
    switch lower(opt.Scale)
        case 'lin'
            y = Etot; ylab = 'Total |E|';
        case 'db'
            y = 20*log10(Etot + eps);
            y = max(y, opt.Floor);
            ylab = 'Total |E| (dB)';
        otherwise
            error('Scale must be ''lin'' or ''dB''.');
    end

    % figure
    if isempty(opt.PhiDeg)
        figname = 'E-field total (|E|)';
    else
        figname = sprintf('E-field total (|E|), \\phi = %g^\\circ', opt.PhiDeg);
    end
    fig = figure('Name', figname, 'NumberTitle','off');

    plot(th_deg, y, 'LineWidth',1.6);
    grid on;
    xlabel('\theta (deg)'); ylabel(ylab);
    title(figname);
end

function fig = plot_NL_components(TH, N, L, comps, varargin)
% Plot selected radiation-vector components vs θ (magnitude only).
% TH    : theta grid (rad or deg), row/col ok
% N     : (#θ x 3) [Nx Ny Nz]
% L     : (#θ x 3) [Lx Ly Lz] (only Lx,Ly used)
% comps : string or cellstr; any of {'Nx','Ny','Nz','Lx','Ly'}
%
% Name-Value options:
%   'Scale'     : 'lin' (default) or 'dB'
%   'Normalize' : true/false (default true in dB, false in lin)
%   'PhiDeg'    : scalar for title (optional)
%   'Floor'     : dB floor (default -60)

    p = inputParser;
    addParameter(p,'Scale','lin');
    addParameter(p,'Normalize',[]);
    addParameter(p,'PhiDeg',[]);
    addParameter(p,'Floor',-60);
    parse(p,varargin{:});
    opt = p.Results;

    % normalize comps input to cellstr lower-case
    if ischar(comps) || (isstring(comps) && isscalar(comps))
        comps = {char(comps)};
    end
    comps = lower(string(comps));

    % columnize TH and ensure N,L sizes
    TH = TH(:);
    assert(size(N,2)==3 && size(L,2)>=2, 'N must be (#θx3), L must be (#θx3) or (#θx2).');
    assert(size(N,1)==numel(TH) && size(L,1)==numel(TH), 'Row count must match numel(TH).');

    % radians or degrees?
    if max(TH) > 2*pi
        th_deg = TH;
    else
        th_deg = rad2deg(TH);
    end

    % map components -> data and labels
    data = struct('nx',abs(N(:,1)), 'ny',abs(N(:,2)), 'nz',abs(N(:,3)), ...
                  'lx',abs(L(:,1)), 'ly',abs(L(:,2)));
    lab  = struct('nx','|N_x|', 'ny','|N_y|', 'nz','|N_z|', ...
                  'lx','|L_x|', 'ly','|L_y|');

    % collect selected traces
    Y = []; legends = {};
    for k = 1:numel(comps)
        key = char(comps(k));
        assert(isfield(data,key), 'Unknown component "%s". Use Nx, Ny, Nz, Lx, or Ly.', key);
        Y = [Y, data.(key)]; %#ok<AGROW>
        legends{end+1} = lab.(key); %#ok<AGROW>
    end

    % default Normalize: true in dB, false in lin
    if isempty(opt.Normalize), opt.Normalize = strcmpi(opt.Scale,'dB'); end

    % normalize across all selected traces
    if opt.Normalize
        mmax = max(Y, [], 'all');
        if mmax==0, mmax=1; end
        Y = Y./mmax;
    end

    % scale
    switch lower(opt.Scale)
        case 'lin'
            Yplot = Y; ylab = 'Magnitude';
        case 'db'
            Yplot = 20*log10(Y + eps);
            Yplot = max(Yplot, opt.Floor);
            ylab = 'Magnitude (dB)';
        otherwise
            error('Scale must be ''lin'' or ''dB''.');
    end

    % figure + plot
    if isempty(opt.PhiDeg)
        figname = 'Radiation-vector components';
    else
        figname = sprintf('Radiation-vector components (\\phi = %g^\\circ)', opt.PhiDeg);
    end
    fig = figure('Name', figname, 'NumberTitle','off');
    plot(th_deg, Yplot, 'LineWidth',1.6);
    grid on;
    xlabel('\theta (deg)'); ylabel(ylab);
    legend(legends, 'Location','best');
    title(figname);
end

