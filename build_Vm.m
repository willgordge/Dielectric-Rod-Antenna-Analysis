function V = build_Vm(k0, eps_r, a0, zc, include_Ms)
% BUILD_V_VECTOR_LOCAL  Assemble Vm (m=1..N) from your finalized formulas.
% Inputs:
%   k0, eps_r  - free-space wavenumber and core permittivity
%   a0         - feed-plane radius
%   zc (1xN)   - testing points (disk centers) along z
%   include_Ms - logical, include magnetic-current term if true
% Output:
%   V (Nx1)    - excitation vector

if nargin<5, include_Ms=false; end

% --- local mode parameters at the feed radius a0
P0 = solve_dispersion(k0, eps_r, a0);
beta   = P0.beta;
krho   = P0.k_rho;
alpha  = P0.alpha_rho;
s0     = P0.s0;
s1     = P0.s1;

N  = numel(zc);
V  = complex(zeros(N,1));

% ---- helper kernels (vectorized)
G3  = @(R) ( (1 + 1i*k0*R - (k0*R).^2) ./ (4*R.^3) ) .* exp(-1i*k0*R );
G4  = @(R) ( ((k0*R).^2 - 3i*k0*R - 3) ./ (4*R.^5) ) .* exp(-1i*k0*R );
GH  = @(R,zm) ( zm.*(1 + 1i*k0*R) ./ (4*R.^3) ) .* exp(-1i*k0*R);

% ---- semi-infinite integral cutoff (simple, robust)
% choose ~10 decay lengths of Knu plus a few wavelengths
rho_cut = @(alpha) max( a0 + 30/max(alpha,1e-12), a0 + 10*(2*pi/k0) );

for m = 1:N
    zm = zc(m);
    R  = @(rho) sqrt(rho.^2 + zm.^2);

    % ----- inside (0..a0)
    fin1 = @(rho) besselj(0,krho*rho) .* ( 2*G3(R(rho)).*rho + G4(R(rho)).*rho.^3 );
    fin2 = @(rho) besselj(2,krho*rho) .* (    G4(R(rho)).*rho.^3 );
    Iin1 = integral(fin1, 0, a0, 'RelTol',1e-6, 'AbsTol',1e-12);
    Iin2 = integral(fin2, 0, a0, 'RelTol',1e-6, 'AbsTol',1e-12);

    Vm = (k0^2*eps_r/(2*krho)) * ( (1 - s1)*Iin1 - (1 + s1)*Iin2 );

    % ----- outside (a0..∞)  [K0/K2 decay fast]
    rho_max = rho_cut(alpha);
    fout1 = @(rho) besselk(0,alpha*rho) .* ( 2*G3(R(rho)).*rho + G4(R(rho)).*rho.^3 );
    fout2 = @(rho) besselk(2,alpha*rho) .* (    G4(R(rho)).*rho.^3 );
    Iout1 = integral(fout1, a0, rho_max, 'RelTol',1e-6, 'AbsTol',1e-12);
    Iout2 = integral(fout2, a0, rho_max, 'RelTol',1e-6, 'AbsTol',1e-12);

    Vm = Vm + (k0^2/(2*alpha))*( besselj(1,krho*a0)/besselk(1,alpha*a0) ) ...
            * ( (1 - s0)*Iout1 + (1 + s0)*Iout2 );

    % ----- optional magnetic-current piece
    if include_Ms
        ghin  = @(rho) rho .* GH(R(rho), zm) .* besselj(0,krho*rho);
        ghout = @(rho) rho .* GH(R(rho), zm) .* besselk(0,alpha*rho);
        ImsIn  = integral(ghin , 0, a0,     'RelTol',1e-6, 'AbsTol',1e-12);
        ImsOut = integral(ghout, a0, rho_max,'RelTol',1e-6, 'AbsTol',1e-12);

        Vm = Vm ...
            - 1i*beta/(4*krho) * (1 - s1) * ImsIn ...
            - 1i*beta/(4*alpha) * ( besselj(1,krho*a0)/besselk(1,alpha*a0) ) ...
                               * (1 - s0) * ImsOut;
    end

    V(m) = Vm;
end
end