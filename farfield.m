%% DRA far-field DIAGNOSTIC solver (feed/disks toggles, phase sign, phi offset)
% Assumes in workspace: a, A, a0, dz, eps_r, k0, N, f, P (and optionally z)
% Needs: solve_dispersion.m

%% ------------------- DIAG OPTIONS -------------------
theta_deg = linspace(0,180,721);     % theta sweep (deg)
phi_deg_list = [0 90];               % plane cuts before offset (deg)
phi_offset_deg = 0;                  % rotate azimuth reference if needed (deg)

include_feed  = true;                % plot with feed contribution
include_disks = true;                % plot with disks contribution
phasor_sign   = +1;                  % +1 => exp(+j k0 z cosθ) ; -1 => exp(-j k0 z cosθ)

normalization.mode = 'max';          % 'max' | 'boresight'
normalization.offset_dB = 0;
plot_title = 'DRA Far-Field |E| (diagnostic)';

line_width = 1.8; grid_on = true;
tail_factor = 30;                    % Kν tail = a + tail_factor/alpha
%% ----------------------------------------------------

%% --- pull & constants ---
need = {'a','A','a0','dz','eps_r','k0','N','f','P'};
for k=1:numel(need)
    if ~evalin('base', sprintf('exist(''%s'',''var'')',need{k}))
        error('Missing "%s" in workspace.', need{k});
    end
end
a     = evalin('base','a(:)');    A   = evalin('base','A(:)');
a0    = evalin('base','a0');      dz  = evalin('base','dz');
eps_r = evalin('base','eps_r');   k0  = evalin('base','k0');
N     = evalin('base','N');       f   = evalin('base','f');
P     = evalin('base','P');

if evalin('base','exist(''z'',''var'')'), zc = evalin('base','z(:)'); else, zc = ((1:N).'-0.5)*dz; end
if any([numel(a) numel(A) numel(P)] ~= N), error('Lengths of a, A, P must equal N.'); end

c0=299792458; mu0=4*pi*1e-7; eps0=1/(mu0*c0^2); eta0=sqrt(mu0/eps0); omega=2*pi*f;

%% --- quick invariants ---
fprintf('[diag] Σ|A| = %.6e, |ΣA| = %.6e\n', sum(abs(A)), abs(sum(A)));

%% --- sanity on dispersion arrays ---
beta = arrayfun(@(p)p.beta, P(:));
kr   = arrayfun(@(p)p.k_rho, P(:));
ar   = arrayfun(@(p)p.alpha_rho, P(:));
sval = arrayfun(@(p)p.s, P(:));

if any(~isreal(kr)) || any(kr<=0)
    warning('Some k_rho are non-positive or complex. Check root tracking.');
end
if any(~isreal(ar)) || any(ar<=0)
    warning('Some alpha_rho are non-positive or complex (leaky?). Tail integration needs care.');
end
dBeta = diff(beta); jumps = find(abs(dBeta) > 0.2*median(abs(dBeta)+eps)); % heuristic
if ~isempty(jumps)
    warning('beta has %d large jumps at indices: %s', numel(jumps), mat2str(jumps(1:min(end,10))));
end

%% --- angles & basis (with phi offset) ---
theta = deg2rad(theta_deg(:)); nT = numel(theta);
phi0  = deg2rad(phi_deg_list(:)).';     % 1×nP
phi   = phi0 + deg2rad(phi_offset_deg); % 1×nP
nP = numel(phi);

ct = cos(theta);  st = sin(theta);
cf = cos(phi);    sf = sin(phi);
c2f = cos(2*phi); s2f = sin(2*phi);

Cx = ct*cf; Cy = ct*sf; Cz = st*ones(1,nP);
Sfx = ones(nT,1)*sf; Cfx = ones(nT,1)*cf;

%% --- FEED terms ---
P0 = solve_dispersion(k0, eps_r, a0, 260);
k_r0=P0.k_rho; a_r0=P0.alpha_rho; beta0=P0.beta; s0f=P0.s0; s1f=P0.s1; sfeed=P0.s;

I0 = compute_I_all(a0, k_r0, a_r0, k0, theta, tail_factor);
J1ka=besselj(1,k_r0*a0); K1aa=besselk(1,a_r0*a0);

T11 = I0.I1./k_r0 - (J1ka./(a_r0*K1aa)).*I0.I2;
T13 = I0.I3./k_r0 - (J1ka./(a_r0*K1aa)).*I0.I4;

brX =  eps_r*(1+s1f).*I0.I3./k_r0 - (J1ka*(1+s0f)/(a_r0*K1aa)).*I0.I4;
brY =  eps_r*(1-s1f).*I0.I1./k_r0 + (J1ka*(1-s0f)/(a_r0*K1aa)).*I0.I2;

Nx_i = (-1i*pi*omega*eps0) * (brX * s2f);
Ny_i = (-1i*pi*omega*eps0) * (brY*ones(1,nP) - brX * c2f);
Nz_i = zeros(nT,nP);

Lx_i = ( 1i*pi*beta0) * ( (1-sfeed)*T11*ones(1,nP) - (1+sfeed)*T13*c2f );
Ly_i = (-1i*pi*beta0) * ( (1+sfeed)*T13*s2f );

%% --- DISK sums (A are segment-integrals: unit weights, no dz) ---
% Kahan accumulators
[Sx,cx]=deal(complex(zeros(nT,1))); [Sy1,cy1]=deal(Sx); [Sy2,cy2]=deal(Sx); [Sz,cz]=deal(Sx);

for i=1:N
    ki=P(i).k_rho; ai=a(i); ai_r=P(i).alpha_rho; bi=P(i).beta; si=P(i).s; Ai=A(i);
    Ii = compute_I_some(ai, ki, ai_r, k0, theta, [1 3 5], tail_factor);
    phase = exp(1i*phasor_sign*k0*zc(i)*cos(theta));   % <--- sign toggle here

    c1 = (bi/ki) * Ai * (1+si) .* Ii.I3 .* phase;   % for Sx, Sy2
    c2 = (bi/ki) * Ai * (1-si) .* Ii.I1 .* phase;   % for Sy1
    c3 = Ai .* Ii.I5 .* phase;                      % for Sz

    [Sx,cx]  = kahan_add(Sx,cx, c1);
    [Sy1,cy1]= kahan_add(Sy1,cy1, c2);
    [Sy2,cy2]= kahan_add(Sy2,cy2, c1);
    [Sz,cz]  = kahan_add(Sz,cz,  c3);
end

Nx_s = ( 1i*pi) * ( Sx * s2f );
Ny_s = ( 1i*pi) * ( Sy1*ones(1,nP) - (Sy2 * c2f) );
Nz_s = (-2i*pi) * ( Sz * sf );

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
xlabel('\theta (deg)'); ylabel('Rel |E| (dB)'); title(plot_title);
lg = arrayfun(@(x)sprintf('\\phi=%g^\\circ (offset %g^\\circ)',x,phi_offset_deg), phi_deg_list,'uni',0);
legend(lg,'Location','best'); if grid_on, grid on; end; xlim([0 180]); ylim([-60 5]+normalization.offset_dB);

% (2) Feed vs Disks magnitudes (per cut)
nexttile; hold on;
Emag_feed  = sqrt(abs(-(eta0*(Nx_i.*Cx + Ny_i.*Cy - Nz_i.*Cz) + (-Lx_i.*Sfx + Ly_i.*Cfx))).^2 + ...
                  abs(-eta0*(-Nx_i.*Sfx + Ny_i.*Cfx) + (Lx_i.*Cx + Ly_i.*Cy)).^2);
Emag_disks = sqrt(abs(-(eta0*(Nx_s.*Cx + Ny_s.*Cy - Nz_s.*Cz))).^2 + ...
                  abs(-eta0*(-Nx_s.*Sfx + Ny_s.*Cfx)).^2);
plot(theta_deg, 20*log10(max(Emag_feed,eps)/max(Emag(:))), 'k--', 'LineWidth',1.2);
plot(theta_deg, 20*log10(max(Emag_disks,eps)/max(Emag(:))), 'r-.', 'LineWidth',1.2);
title('Source contribution vs total (dB)'); legend('Feed','Disks'); grid on; xlim([0 180]);

% (3) Ratio |Disks|/|Feed|
nexttile; hold on;
ratio = max(Emag_disks,eps)./max(Emag_feed,eps);
plot(theta_deg, 20*log10(ratio), 'LineWidth',1.2); yline(0,'k:');
title('|Disks| / |Feed| (dB)'); xlabel('\theta (deg)'); grid on; xlim([0 180]);

% (4) Dispersion quicklook
nexttile; yyaxis left; plot((1:N)*dz, beta, 'LineWidth',1);
ylabel('\beta'); yyaxis right; plot((1:N)*dz, kr, '--', (1:N)*dz, ar, ':', 'LineWidth',1);
legend('\beta','k_\rho','\alpha_\rho','Location','best'); xlabel('z (m)'); title('Dispersion along rod'); grid on;

%% --- helpers
function [S,c]=kahan_add(S,c,y), t=S+(y-c); c=(t-S)-(y-c); S=t; end
function I = compute_I_all(a, kr, ar, k0, theta, tail)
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
