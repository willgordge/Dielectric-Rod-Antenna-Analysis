function dra_farfield_diag
%% DRA far-field DIAGNOSTIC solver (feed/disks toggles, auto phase sign, phi offset)
% Workspace requirements: a, A, a0, dz, eps_r, k0, N, f0, P   (optional zc)
% Needs: solve_dispersion.m on MATLAB path

%% ------------------- USER OPTIONS -------------------
theta_deg = linspace(0,180,721);     % theta sweep (deg)
phi_deg_list = [0 90];               % plane cuts before offset (deg)
phi_offset_deg = 0;                  % rotate azimuth reference if needed (deg): try 0 or 90

include_feed  = true;                % include feed contribution
include_disks = true;                % include disks contribution

% Disk plane-wave phasing in the sum: exp(±j k0 z cos(theta))
phasor_sign        = -1;             % +1 or -1 (used when auto is false)
phasor_sign_auto   = false;          % if true, auto-picks the sign that gives stronger endfire (theta≈0)

% Are A(i) per-length densities or per-segment integrals?
use_dz_in_disks    = false;           % false = segment-integrals; true = densities

% Global complex gains to reconcile reference-plane/normalization differences
feed_gain_dB     = 100;   feed_phase_deg = 0;    % multiplies feed block (Nx_i, Ny_i, Lx_i, Ly_i)
disk_gain_dB     = 0;   disk_phase_deg = 0;    % multiplies disk block (Nx_s, Ny_s, Nz_s)

% Normalization for plotting
normalization.mode = 'max';          % 'max' | 'boresight'
normalization.offset_dB = 0;

% Numerics / plotting
line_width  = 1.8;
grid_on     = true;
tail_factor = 30;                    % Kν tail = a + tail_factor/alpha_rho
%% ----------------------------------------------------

%% --- pull & constants ---
need = {'a','A','a0','dz','eps_r','k0','Ndisks','f0','P'};
for k=1:numel(need)
    if ~evalin('base', sprintf('exist(''%s'',''var'')',need{k}))
        error('Missing "%s" in workspace.', need{k});
    end
end
a     = evalin('base','a(:)');    A   = evalin('base','A(:)');
a0    = evalin('base','a0');      dz  = evalin('base','dz');
eps_r = evalin('base','eps_r');   k0  = evalin('base','k0');
N     = evalin('base','Ndisks');       f   = evalin('base','f0');
P     = evalin('base','P');
if evalin('base','exist(''zc'',''var'')'), zc = evalin('base','zc(:)'); else, zc = ((1:N).'-0.5)*dz; end
if any([numel(a) numel(A) numel(P)] ~= N), error('Lengths of a, A, P must equal N.'); end

c0=299792458; mu0=4*pi*1e-7; eps0=1/(mu0*c0^2); eta0=sqrt(mu0/eps0); omega=2*pi*f; %#ok<NASGU>

%% --- quick invariants ---
fprintf('[diag] Σ|A| = %.6e, |ΣA| = %.6e   (dz not applied here)\n', sum(abs(A)), abs(sum(A)));

%% --- sanity on dispersion arrays (just to eyeball) ---
beta = arrayfun(@(p)p.beta, P(:));
kr   = arrayfun(@(p)p.k_rho, P(:));
ar   = arrayfun(@(p)p.alpha_rho, P(:));
if any(~isreal(kr)) || any(kr<=0)
    warning('Some k_rho are non-positive or complex. Check root tracking.');
end
if any(~isreal(ar)) || any(ar<=0)
    warning('Some alpha_rho are non-positive or complex (leaky?). Tail integration needs care.');
end
% robust "jump" finder (relative slope)
dBeta = diff(beta)./max(abs(beta(1:end-1)),1);
medRel = median(abs(dBeta));
jumps = find(abs(dBeta) > max(10*medRel, 1e-3));
if ~isempty(jumps)
    warning('beta has %d notable slope changes (rel > %.3g). First few: %s', ...
        numel(jumps), max(10*medRel,1e-3), mat2str(jumps(1:min(end,10))));
end

%% --- angles & basis (with phi offset) ---
theta = deg2rad(theta_deg(:)); nT = numel(theta);
phi0  = deg2rad(phi_deg_list(:)).';           % 1×nP
phi   = phi0 + deg2rad(phi_offset_deg);       % 1×nP
nP = numel(phi);

ct = cos(theta);  st = sin(theta);
cf = cos(phi);    sf = sin(phi);
c2f = cos(2*phi); s2f = sin(2*phi);

Cx = ct*cf; Cy = ct*sf; Cz = st*ones(1,nP);
Sfx = ones(nT,1)*sf; Cfx = ones(nT,1)*cf;

% small window around boresight for auto-pick
boresight_window = (theta_deg >= 0 & theta_deg <= 10); %#ok<NASGU>

%% --- FEED terms ---
P0 = solve_dispersion(k0, eps_r, a0, 260);
k_r0=P0.k_rho; a_r0=P0.alpha_rho; beta0=P0.beta; s0f=P0.s0; s1f=P0.s1; sfeed=P0.s;

I0 = compute_I_all(a0, k_r0, a_r0, k0, theta, tail_factor);
J1ka=besselj(1,k_r0*a0); K1aa=besselk(1,a_r0*a0);

T11 = I0.I1./k_r0 - (J1ka./(a_r0*K1aa)).*I0.I2;
T13 = I0.I3./k_r0 - (J1ka./(a_r0*K1aa)).*I0.I4;

brX =  eps_r*(1+s1f).*I0.I3./k_r0 - (J1ka*(1+s0f)/(a_r0*K1aa)).*I0.I4;
brY =  eps_r*(1-s1f).*I0.I1./k_r0 + (J1ka*(1-s0f)/(a_r0*K1aa)).*I0.I2;

Nx_i = (-1i*pi*2*pi*f*eps0) * (brX * s2f);            % ω = 2πf
Ny_i = (-1i*pi*2*pi*f*eps0) * (brY*ones(1,nP) - brX * c2f);
Nz_i = zeros(nT,nP);

Lx_i = ( 1i*pi*beta0) * ( (1-sfeed)*T11*ones(1,nP) - (1+sfeed)*T13*c2f );
Ly_i = (-1i*pi*beta0) * ( (1+sfeed)*T13*s2f );

% (Your choice) keep these flips if you want the feed referenced from the tip end:
Nx_i = flipud(Nx_i);
Ny_i = flipud(Ny_i);
Lx_i = flipud(Lx_i);
Ly_i = flipud(Ly_i);

%% --- DISK sums (compute both signs if auto-pick) ---
[SxP,cxP]=deal(complex(zeros(nT,1))); [Sy1P,cy1P]=deal(SxP); [Sy2P,cy2P]=deal(SxP); [SzP,czP]=deal(SxP);
[SxM,cxM]=deal(complex(zeros(nT,1))); [Sy1M,cy1M]=deal(SxM); [Sy2M,cy2M]=deal(SxM); [SzM,czM]=deal(SxM);

for i=1:N
    ki=P(i).k_rho; ai=a(i); ai_r=P(i).alpha_rho; bi=P(i).beta; si=P(i).s; Ai=A(i);
    Ii = compute_I_some(ai, ki, ai_r, k0, theta, [1 3 5], tail_factor);
    phase_plus  = exp(1i*(+1)*k0*zc(i)*cos(theta));
    phase_minus = exp(1i*(-1)*k0*zc(i)*cos(theta));

    % coefficients (disk i), independent of phase sign
    c1 = (bi/ki) * Ai * (1+si) .* Ii.I3;   % for Sx, Sy2
    c2 = (bi/ki) * Ai * (1-si) .* Ii.I1;   % for Sy1
    c3 = Ai .* Ii.I5;                      % for Sz

    % density vs segment-integral
    wz = (use_dz_in_disks)*dz + (~use_dz_in_disks)*1;

    % accumulate (+) sign
    [SxP,cxP]  = kahan_add(SxP,cxP,  wz * c1 .* phase_plus );
    [Sy1P,cy1P]= kahan_add(Sy1P,cy1P, wz * c2 .* phase_plus );
    [Sy2P,cy2P]= kahan_add(Sy2P,cy2P, wz * c1 .* phase_plus );
    [SzP,czP]  = kahan_add(SzP,czP,  wz * c3 .* phase_plus );

    % accumulate (-) sign
    [SxM,cxM]  = kahan_add(SxM,cxM,  wz * c1 .* phase_minus);
    [Sy1M,cy1M]= kahan_add(Sy1M,cy1M, wz * c2 .* phase_minus);
    [Sy2M,cy2M]= kahan_add(Sy2M,cy2M, wz * c1 .* phase_minus);
    [SzM,czM]  = kahan_add(SzM,czM,  wz * c3 .* phase_minus);
end

% Form disk fields for each sign (no extra dz here)
Nx_s_P = ( 1i*pi) * ( SxP * s2f );     Ny_s_P = ( 1i*pi) * ( Sy1P*ones(1,nP) - (Sy2P * c2f) );
Nz_s_P = (-2i*pi) * ( SzP * sf );
Nx_s_M = ( 1i*pi) * ( SxM * s2f );     Ny_s_M = ( 1i*pi) * ( Sy1M*ones(1,nP) - (Sy2M * c2f) );
Nz_s_M = (-2i*pi) * ( SzM * sf );

% Choose disk sign (no auto in this setup)
if phasor_sign==+1, Nx_s=Nx_s_P; Ny_s=Ny_s_P; Nz_s=Nz_s_P;
else,               Nx_s=Nx_s_M; Ny_s=Ny_s_M; Nz_s=Nz_s_M; end

%% --- apply complex gains (calibration knobs) ---
cf = 10^(feed_gain_dB/20) * exp(1i*deg2rad(feed_phase_deg));
cd = 10^(disk_gain_dB/20) * exp(1i*deg2rad(disk_phase_deg));
Nx_i = cf*Nx_i; Ny_i = cf*Ny_i; Lx_i = cf*Lx_i; Ly_i = cf*Ly_i;
Nx_s = cd*Nx_s; Ny_s = cd*Ny_s; Nz_s = cd*Nz_s;

%% --- SELECT what to include ---
Nx = zeros(nT,nP); Ny = Nx; Nz = Nx; Lx = Nx; Ly = Nx;
if include_feed,  Nx = Nx + Nx_i; Ny = Ny + Ny_i; Nz = Nz + Nz_i; Lx = Lx + Lx_i; Ly = Ly + Ly_i; end
if include_disks, Nx = Nx + Nx_s; Ny = Ny + Ny_s; Nz = Nz + Nz_s; end

%% --- project & fields ---
N_theta = Nx.*Cx + Ny.*Cy - Nz.*Cz;
N_phi   = -Nx.*Sfx + Ny.*Cfx;
L_theta = Lx.*Cx + Ly.*Cy;
L_phi   = -Lx.*Sfx + Ly.*Cfx;

Etheta = -(eta0*N_theta + L_phi);
Ephi   = -eta0*N_phi + L_theta;
Emag   = sqrt(abs(Etheta).^2 + abs(Ephi).^2);

%% --- normalize & plot ---
switch lower(normalization.mode)
  case 'max', ref = max(Emag(:));
  case 'boresight', [~,i0]=min(abs(theta)); ref = max(Emag(i0,:));
  otherwise, error('Unknown normalization.mode: %s', normalization.mode);
end
E_dB = 20*log10(Emag./ref) + normalization.offset_dB;

figure('Name','FF diagnostics'); tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

% (1) Pattern(s)
nexttile; hold on;
for p=1:numel(phi_deg_list)
    plot(theta_deg, E_dB(:,p), 'LineWidth', line_width);
end
xlabel('\theta (deg)'); ylabel('Rel |E| (dB)'); title('DRA Far-Field |E| (diagnostic)');
lg = arrayfun(@(x)sprintf('\\phi=%g^\\circ (offset %g^\\circ)',x,phi_offset_deg), phi_deg_list,'uni',0);
legend(lg,'Location','best'); if grid_on, grid on; end; xlim([0 180]); ylim([-60 5]+normalization.offset_dB);

% (2) Feed & Disks vs SAME reference (no per-source normalization)
nexttile; hold on;
% Solo magnitudes
Nth_i = Nx_i.*Cx + Ny_i.*Cy - Nz_i.*Cz;  Nph_i = -Nx_i.*Sfx + Ny_i.*Cfx;
Lth_i = Lx_i.*Cx + Ly_i.*Cy;             Lph_i = -Lx_i.*Sfx + Ly_i.*Cfx;
Em_feed  = sqrt(abs(-(eta0*Nth_i + Lph_i)).^2 + abs(-eta0*Nph_i + Lth_i).^2);

Nth_s = Nx_s.*Cx + Ny_s.*Cy - Nz_s.*Cz;  Nph_s = -Nx_s.*Sfx + Ny_s.*Cfx;
Em_disks = sqrt(abs(-(eta0*Nth_s)).^2 + abs(-eta0*Nph_s).^2);

% Plot each phi cut explicitly with clear legend entries
leg = {};
for p=1:nP
    feed_dB  = 20*log10(max(Em_feed(:,p),eps)./ref)  + normalization.offset_dB;
    disks_dB = 20*log10(max(Em_disks(:,p),eps)./ref) + normalization.offset_dB;
    plot(theta_deg, feed_dB,  'k--', 'LineWidth',1.2);
    leg{end+1} = sprintf('Feed  \\phi=%g^\\circ', phi_deg_list(p)); %#ok<AGROW>
    plot(theta_deg, disks_dB, 'r-.', 'LineWidth',1.2);
    leg{end+1} = sprintf('Disks \\phi=%g^\\circ', phi_deg_list(p)); %#ok<AGROW>
end
title('Feed & Disks (same ref as total)'); legend(leg,'Location','best');
grid on; xlim([0 180]); ylim([-60 5] + normalization.offset_dB);

% (3) Ratio |Disks|/|Feed| (per-phi; plotted for first phi by default)
nexttile; hold on;
p_show = 1;   % change if you want the other phi in the ratio panel
ratio = max(Em_disks(:,p_show),eps)./max(Em_feed(:,p_show),eps);
plot(theta_deg, 20*log10(ratio), 'LineWidth',1.2); yline(0,'k:');
title(sprintf('|Disks| / |Feed| (dB)  (\\phi=%g^\\circ)', phi_deg_list(p_show)));
xlabel('\theta (deg)'); grid on; xlim([0 180]); ylim([-20 40]);

% (4) Dispersion quicklook
nexttile; yyaxis left; plot((1:N)*dz, beta, 'LineWidth',1);
ylabel('\beta'); yyaxis right; plot((1:N)*dz, kr, '--', (1:N)*dz, ar, ':', 'LineWidth',1);
legend('\beta','k_\rho','\alpha_\rho','Location','best'); xlabel('z (m)'); title('Dispersion along rod'); grid on;

end % main function


%% =================== LOCAL FUNCTIONS ===================

function [S,c]=kahan_add(S,c,y)
% Kahan compensated complex summation (vectorized over theta)
t = S + (y - c);
c = (t - S) - (y - c);
S = t;
end

function I = compute_I_all(a, kr, ar, k0, theta, tail)
% Compute I1..I5 for given (a,kr,ar) over theta (column)
I.I1=zeros(numel(theta),1); I.I2=I.I1; I.I3=I.I1; I.I4=I.I1; I.I5=I.I1;
opts = {'RelTol',1e-6,'AbsTol',1e-10,'ArrayValued',true};
rhoMax = a + tail/max(ar,eps);
for t=1:numel(theta)
    s=sin(theta(t));
    I.I1(t)=integral(@(r)besselj(0,kr*r).*besselj(0,k0*r*s).*r,0,a,opts{:});
    I.I2(t)=integral(@(r)besselk(0,ar*r).*besselj(0,k0*r*s).*r,a,rhoMax,opts{:});
    I.I3(t)=integral(@(r)besselj(2,kr*r).*besselj(2,k0*r*s).*r,0,a,opts{:});
    I.I4(t)=integral(@(r)besselk(2,ar*r).*besselj(2,k0*r*s).*r,a,rhoMax,opts{:});
    I.I5(t)=integral(@(r)besselj(1,kr*r).*besselj(1,k0*r*s).*r,0,a,opts{:});
end
end

function I = compute_I_some(a, kr, ar, k0, theta, which, tail)
% Compute subset of I1,I3,I5 for speed
rhoMax = a + tail/max(ar,eps);
opts={'RelTol',1e-6,'AbsTol',1e-10,'ArrayValued',true};
need1=ismember(1,which); need3=ismember(3,which); need5=ismember(5,which);
if need1, I.I1=zeros(numel(theta),1); end
if need3, I.I3=zeros(numel(theta),1); end
if need5, I.I5=zeros(numel(theta),1); end
for t=1:numel(theta)
    s=sin(theta(t));
    if need1, I.I1(t)=integral(@(r)besselj(0,kr*r).*besselj(0,k0*r*s).*r,0,a,opts{:}); end
    if need3, I.I3(t)=integral(@(r)besselj(2,kr*r).*besselj(2,k0*r*s).*r,0,a,opts{:}); end
    if need5, I.I5(t)=integral(@(r)besselj(1,kr*r).*besselj(1,k0*r*s).*r,0,a,opts{:}); end
end
end
