% run_MoM.m  — generalized profile selection

% inputs
f0   = 10e9;
c0   = 0.3e9;
k0   = 2*pi*f0/c0;
eps_r = 2.1;

lambda0 = c0/f0;



%for piecewise
piecewise = true;
dft = 15.582e-3;
dcd = 11.926e-3;
dtt = 7.085e-3;
lft = 24;
lcd = 96;
ltt = 15;

L  = 4*lambda0;
L = (lft+lcd+ltt)*1e-3;
N  = 400;
Ndisks = N;
dz = L/N;
zc = ((1:N)-0.5)*dz;                % disk centers

a0   = 15e-3/2;                  % feed radius
%a_tip= 15e-3/2;                  % tip radius (for many profiles)

% ----------------------------
% Choose a profile and params:
% ----------------------------
profile = "piecewise3";  % try: "linear"|"exponential"|"piecewise3"|"ripple"|"halfcos"|"raisedcos"|"custom_interp"
if piecewise
    if profile ~= "piecewise3"
        print("Choose profile properly: mismatch, defaulting to piecewise3")
    end
    profile = "piecewise3";
    a0 = dft/2;
    L=(lft+lcd+ltt)*1e-3;
end


switch profile
case "uniform"
    p = struct('aL', a0);
case "linear"
    p = struct('aL', a_tip);                                   % end radius
case "exponential"
    p = struct('aL', a_tip);                                   % end radius

case "stepped"
    % Choose ONE of the two breakpoint styles:
    % (A) absolute breakpoints in mm:
    %   z_mm = [z1]           with a = [a1 a2]         -> 2 sections
    %   z_mm = [z1 z2]        with a = [a1 a2 a3]      -> 3 sections
    p = struct( ...
        'z_mm', [120], ...              % mm; 1 or 2 values; must be in (0, L*1e3)
        'a',    [a0, 5e-3/2] ...       % radii [m]; length = numSections (= numel(z_mm)+1)
    );
    % (B) or fractions of L (uncomment to use this instead)
    % p = struct('z_frac',[0.25 0.75], 'a',[a0 10e-3 6e-3]);

case "piecewise3"
    % Three sections by ABSOLUTE lengths (in millimetres):
    % L1_mm: feed taper (a0 -> aConst)
    % L2_mm: constant section (aConst)
    % L3_mm: terminal taper (aConst -> aEnd). If omitted, it's computed as L - (L1_mm + L2_mm).
    %
    % Radii are in metres (SI), lengths in mm for convenience.
    p = struct('aConst', dcd/2, ...   % constant-section radius [m]
               'aEnd',   dtt/2,  ...   % terminal tip radius [m]
               'L1_mm',  lft,        ...   % feed taper length [mm]   <-- set yours
               'L2_mm',  lcd,        ...   % constant section length [mm] <-- set yours
               'L3_mm',  ltt);             % terminal taper length [mm]
  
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
    error('Unknown profile "%s".', profile);
end

% Build the profile function a(z)
a_fun = build_profile(profile, L, a0, p);

% Evaluate radii at disk centers
a = a_fun(zc);

% ----------------------------
% MoM build & solve
% ----------------------------
[Z, P] = build_Zmn(k0, eps_r, zc, a, dz);   % your existing routine
V      = build_Vm(k0, eps_r, a0, zc, 'false');
Z = 1.*Z;
V = 1.*V;
A      = Z \ V;
A_avg = averageEnvelope(A, 10);




A_mag_phase(true, profile + '_magphase.svg')
rod_heatmap(zc, a, A_avg, 'Filename',profile + '_heatmap.svg');
