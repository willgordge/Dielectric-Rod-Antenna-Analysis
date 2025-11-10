function [Z, P] = build_Zmn(k0, eps_r, zc, a, dz)
% BUILD_Z_MATRIX_LOCAL  Assemble Z(m,n) using local HE11 params per disk.
% Inputs:
%   k0, eps_r       - free-space wavenumber and core permittivity
%   zc (1xN)        - disk center z-locations
%   a  (1xN)        - disk radii a_n at zc(n)
%   dz              - disk thickness
% Outputs:
%   Z (NxN)         - MoM system matrix
%   P (1xN struct)  - local modal params per disk (beta,k_rho,alpha_rho,s,s0,s1)

c0  = 299792458;
mu0 = 4*pi*1e-7;
omega = k0*c0;

N = numel(zc);
Z = complex(zeros(N));
P = repmat(struct('beta',[],'k_rho',[],'alpha_rho',[], ...
                  'u',[],'v',[],'s',[],'s0',[],'s1',[]), 1, N);

% --- local modal params per disk (warm start with previous beta)
beta_guess = [];
for n = 1:N
    P(n) = solve_dispersion(k0, eps_r, a(n), beta_guess);
    beta_guess = P(n).beta;
end

% --- predefine kernels as nested funcs (capture k0, mu0, omega, dz)
    function g1 = G1_of_R(R)
        g1 = (omega*mu0*dz) .* ((k0^2*R.^2 - 1i*k0*R - 1) ./ (4*R.^3)) .* exp(-1i*k0*R);
    end
    function g2 = G2_of_R(R)
        g2 = (omega*mu0*dz) .* ((1i*k0^2*R.^2 + 3*k0*R - 3i) ./ (4*R.^5)) .* exp(-1i*k0*R);
    end

% --- build Z
for m = 1:N
    zm = zc(m);
    for n = 1:N
        zn = zc(n); an = a(n);
        Dz = zm - zn;
        Dz_eff = sqrt(Dz^2 + (m==n)*(dz/4)^2);  % self-term lift

        beta  = P(n).beta;
        krho  = P(n).k_rho;
        s     = P(n).s;

        % integrands
        R = @(rho) sqrt(rho.^2 + Dz_eff.^2);
        f1 = @(rho) besselj(0, krho*rho) .* G1_of_R(R(rho));
        f2 = @(rho) (rho.^2) .* besselj(0, krho*rho) .* G2_of_R(R(rho));
        f3 = @(rho) (rho.^3) .* besselj(2, krho*rho) .* G2_of_R(R(rho));
        f4 = @(rho) (rho    ) .* besselj(1, krho*rho) .* G2_of_R(R(rho));

        % quadrature
        I1 = integral(f1, 0, an, 'RelTol',1e-6,'AbsTol',1e-12);
        I2 = integral(f2, 0, an, 'RelTol',1e-6,'AbsTol',1e-12);
        I3 = integral(f3, 0, an, 'RelTol',1e-6,'AbsTol',1e-12);
        I4 = integral(f4, 0, an, 'RelTol',1e-6,'AbsTol',1e-12);

        % assemble entry
        Z(m,n) = (1i*beta/(2*krho))*(1 - s)*(m==n) ...
               + (1i*beta/krho)*(1 - s)*I1 ...
               + (1i*beta/(2*krho))*(1 - s)*I2 ...
               - (1i*beta/(2*krho))*(1 + s)*I3 ...
               + Dz*I4;
    end
end
end
