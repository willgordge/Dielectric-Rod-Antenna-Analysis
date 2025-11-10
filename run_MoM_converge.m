function run_MoM_converge()
% RUN_MOM_CONVERGE
% Minimal MoM convergence study (linear taper only).
% - Fixes geometry to a linear taper: a(z) = a0 + (a_term - a0) * (z/L)
% - Sweeps over a list of disk counts Ns
% - Solves A = Z\V for each N
% - Plots smoothed |A| envelope vs z/L; curves overlay in ascending N
%
% Dependencies expected in your workspace:
%   build_Zmn(k0, eps_r, zc, a, dz)
%   build_Vmn(k0, eps_r, a0, zc, use_delta)   % use_delta can be false
%
% If you don't have averageEnvelope(), this file uses a simple movmean.
%
% -------------------------------------------------------------------------

%% ----- User controls -----
f0      = 10e9;          % Hz
c0      = 299792458;     % m/s
eps_r   = 2.1;           % dielectric core relative permittivity
L_mult  = 4.0;           % rod electrical length in free-space wavelengths
a0      = 18.15e-3/2;    % m, feed radius
a_term  = 9.394e-3/2;    % m, terminal radius (tip)
Ns      = [10 20 50 100 200 400 1000];  % disks to sweep (ascending)
avgWin_frac = 0.03;      % smoothing window as fraction of N (e.g., 3% -> 0.03)

save_svg = false;         % export figure
svg_name = 'Aavg_convergence.svg';

%% ----- Derived constants -----
lambda0 = c0/f0;
k0      = 2*pi/lambda0;
L       = L_mult * lambda0;

%% ----- Figure setup -----
figure('Color','w'); clf;
hold on; grid on; box on;

cmap = lines(numel(Ns));  % distinct colors

%% ----- Sweep N and plot -----
for iN = 1:numel(Ns)
    N  = Ns(iN);
    dz = L/N;
    zc = ((1:N)-0.5) * dz;           % disk-center z locations (0..L)

    % Linear taper profile (hard-coded)
    a  = a0 + (a_term - a0) * (zc / L);

    % Build & solve MoM
    [Z, ~] = build_Zmn(k0, eps_r, zc, a, dz);
    V      = build_Vm(k0, eps_r, a0, zc, false);
    A      = Z \ V;

    % Smoothed magnitude envelope of A
    win = max(3, round(avgWin_frac * N));           % ensure >=3
    A_env = movmean(abs(A(:)).', win, 'Endpoints','shrink');

    % Normalize per-curve for shape comparison
    A_env = A_env / max(A_env);

    % Plot vs normalized length
    plot(zc/L, A_env, 'LineWidth', 1.6, 'Color', cmap(iN,:), ...
        'DisplayName', sprintf('N = %d', N));
end

xlabel('z / L', 'Interpreter','tex');
ylabel('|A_{avg}| (normalized)', 'Interpreter','tex');
title('Convergence of Averaged Weights with Disk Count N');
legend('Location','best'); drawnow;

if save_svg
    try
        set(gcf, 'Renderer','painters');  % vector export
        print(gcf, svg_name, '-dsvg', '-painters');
        fprintf('Saved: %s\n', svg_name);
    catch ME
        warning('Could not save SVG: %s', ME.message);
    end
end

end
