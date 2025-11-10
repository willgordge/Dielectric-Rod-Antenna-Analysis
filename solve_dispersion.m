function P = solve_dispersion(k0, eps_r, a, beta_init)
% LOCAL_MODE_PARAMS  Local HE11 mode parameters at radius a (Bostani Eq. (3))
% Inputs:
%   k0        - free-space wavenumber (2*pi*f0/c0)  [1/m]
%   eps_r     - relative permittivity of rod core   [-]
%   a         - local disk radius                   [m]
%   beta_init - (optional) initial guess for beta   [1/m]
% Outputs (struct P):
%   beta, k_rho, alpha_rho, u, v, s, s0, s1
%
% Uses dispersion:
%   [ eps_r*A + B ] * [ A + B ] = ( eps_r/u^2 + 1/v^2 ) * ( 1/u^2 + 1/v^2 )
% where A = J1'(u)/(u J1(u)), B = K1'(v)/(v K1(v)).

% ---- constants & guards
k1 = k0*sqrt(eps_r);
tiny = 1e-14;

% ---- define residual F(beta)
    function F = residual(beta)
        % enforce real, bounded beta
        beta = real(beta);
        kr2 = max(eps_r*k0^2 - beta.^2, 0);
        ar2 = max(beta.^2 - k0^2,          0);
        k_rho    = sqrt(kr2);
        alpha_rho= sqrt(ar2);

        u = k_rho*a;   v = alpha_rho*a;

        % Avoid singular divisions (use small floor where necessary)
        u = max(u, sqrt(tiny));
        v = max(v, sqrt(tiny));

        % Bessel values and derivatives
        J1  = besselj(1,u);   J0 = besselj(0,u);   J2 = besselj(2,u);
        K1  = besselk(1,v);   K0 = besselk(0,v);   K2 = besselk(2,v);

        J1p = 0.5*(J0 - J2);      % J1'(u)
        K1p = -0.5*(K0 + K2);     % K1'(v)

        uJ1 = u.*J1;   vK1 = v.*K1;
        % guard against division by 0
        uJ1 = uJ1 + (abs(uJ1)<tiny).*sign(uJ1 + (uJ1==0)).*tiny;
        vK1 = vK1 + (abs(vK1)<tiny).*sign(vK1 + (vK1==0)).*tiny;

        A = J1p./uJ1;
        B = K1p./vK1;

        LHS = (eps_r*A + B).*(A + B);
        RHS = (eps_r./u.^2 + 1./v.^2).*(1./u.^2 + 1./v.^2);

        F = real(LHS - RHS);   % real scalar residual
    end

% ---- bracket and solve for beta (k0 < beta < k1)
blo = max(k0*(1+1e-6), k0 + 1e-6*k0);
bhi = min(k1*(1-1e-6), k1 - 1e-6*k1);

% optional warm start
if nargin>=4 && ~isempty(beta_init)
    guess = min(max(beta_init, blo), bhi);
else
    guess = (blo + bhi)/2;
end

% try to find a sign change; if none, use closest point as seed
bgrid = linspace(blo, bhi, 200);
Fgrid = arrayfun(@residual, bgrid);
ix = find(Fgrid(1:end-1).*Fgrid(2:end) < 0, 1, 'first');

if ~isempty(ix)
    br = [bgrid(ix) bgrid(ix+1)];
    beta = fzero(@residual, br);
else
    % fall back: seed with min |F| (fzero accepts a scalar seed)
    [~, imin] = min(abs(Fgrid));
    beta = fzero(@residual, bgrid(imin));
end

% ---- compute final quantities
kr2 = max(eps_r*k0^2 - beta^2, 0);
ar2 = max(beta^2 - k0^2,      0);
k_rho     = sqrt(kr2);
alpha_rho = sqrt(ar2);
u = k_rho*a;  v = alpha_rho*a;
u = max(u, sqrt(tiny)); v = max(v, sqrt(tiny));

J1  = besselj(1,u);   J0 = besselj(0,u);   J2 = besselj(2,u);
K1  = besselk(1,v);   K0 = besselk(0,v);   K2 = besselk(2,v);
J1p = 0.5*(J0 - J2);
K1p = -0.5*(K0 + K2);

A = J1p./(u.*J1 + (abs(u.*J1)<tiny).*tiny);
B = K1p./(v.*K1 + (abs(v.*K1)<tiny).*tiny);

s  = (1./u.^2 + 1./v.^2) ./ (A + B);
s0 = (beta^2/k0^2)      .* s;
s1 = (beta^2/(eps_r*k0^2)).* s;

% ---- pack output
P.beta = beta;
P.k_rho = k_rho;
P.alpha_rho = alpha_rho;
P.u = u; P.v = v;
P.s = s; P.s0 = s0; P.s1 = s1;
end
