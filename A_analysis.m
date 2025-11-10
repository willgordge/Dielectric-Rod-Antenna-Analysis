function A_analysis()
% A_analysis — overlay |A|, phase(A), beta_est, beta_modal with checkboxes,
% normalized for visibility, and export to Desktop/plots as SVG using print -dsvg.

    % ----- load required data from base workspace -----
    zc = evalin('base','zc');
    A  = evalin('base','A');
    P  = evalin('base','P');

    z = zc(:); A = A(:);
    phi = unwrap(angle(A));                  % [rad]
    beta_est  = diff(phi)./diff(z);        % [1/m], length N-1
    z_mid     = (z(1:end-1) + z(2:end))/2;  % midpoints for beta_est
    beta_modal = arrayfun(@(Pn) Pn.beta, P);
    beta_modal = beta_modal(:);

    % ----- prep & normalize for visibility (protect zero ranges) -----
    A_mag   = abs(A);
    phi_deg = rad2deg(phi);

    maxA  = max(A_mag);                   if maxA==0, maxA = 1; end
    rPhi  = max(phi_deg) - min(phi_deg);  if rPhi==0, rPhi = 1; end
    rBE   = max(beta_est) - min(beta_est);if rBE==0,  rBE = 1; end
    rBM   = max(beta_modal)-min(beta_modal); if rBM==0, rBM = 1; end

    A_norm  = A_mag / maxA;
    Phi_n   = (phi_deg - min(phi_deg)) / rPhi;
    BE_n    = (beta_est - min(beta_est)) / rBE;
    BM_n    = (beta_modal - min(beta_modal)) / rBM;

    % ----- classic figure + axes (so print -dsvg works) -----
    fig = figure('Name','A analysis (normalized overlay)','Position',[100 100 1100 600]);
    ax  = axes('Parent',fig,'Position',[0.08 0.15 0.68 0.78]); hold(ax,'on'); grid(ax,'on');
    xlabel(ax,'z [m]');
    ylabel(ax,'Normalized amplitude (0–1)');
    title(ax,'Normalized: |A_n|, phase(A_n), \beta_{est}, \beta_{modal}');

    % ----- plot lines -----
    hMag  = plot(ax, z,     A_norm, '-o', 'LineWidth',1.2, 'DisplayName','|A_n| (norm)');
    hPhi  = plot(ax, z,     Phi_n,  '-',  'LineWidth',1.5, 'DisplayName','phase(A_n) [norm]');
    hBEst = plot(ax, z_mid, BE_n,   '--', 'LineWidth',1.5, 'DisplayName','\beta_{est} [norm]');
    hBMod = plot(ax, z,     BM_n,   ':',  'LineWidth',2.0, 'DisplayName','\beta_{modal} [norm]');
    legend(ax,'Location','best');

    % ----- checkbox panel -----
    % Using uicontrol so we stay in classic figure land
    uip = uipanel('Parent',fig,'Title','Show/Hide','Units','normalized','Position',[0.78 0.35 0.2 0.5]);

    mkbox(uip,'|A_n| (norm)',      0.80, hMag);
    mkbox(uip,'phase(A_n) [norm]', 0.65, hPhi);
    mkbox(uip,'\beta_{est} [norm]',0.50, hBEst);
    mkbox(uip,'\beta_{modal} [norm]',0.35, hBMod);

    uicontrol('Parent',uip,'Style','text','Units','normalized','Position',[0.08 0.08 0.84 0.10], ...
              'String','All traces normalized 0–1','HorizontalAlignment','left');

    % ----- export to Desktop/plots as SVG -----
    userDesktop = getenv('USERPROFILE');       % Windows
    if isempty(userDesktop)
        userDesktop = getenv('HOME');          % macOS/Linux
    end
    exportDir = fullfile(userDesktop,'Desktop','plots');
    if ~exist(exportDir,'dir'), mkdir(exportDir); end
    outFile = fullfile(exportDir,'A_analysis_overlay.svg');

    % Use classic print to SVG (works on standard figures)
    print(fig, outFile, '-dsvg');   % true vector SVG
    fprintf('Exported SVG to: %s\n', outFile);

    % ===== helpers =====
    function mkbox(parent,txt,ypos,hLine)
        uicontrol('Parent',parent,'Style','checkbox','Units','normalized', ...
                  'Position',[0.08 ypos 0.84 0.12], 'String',txt,'Value',1, ...
                  'Callback',@(src,~) set(hLine,'Visible', vis(src.Value)));
    end
    function v = vis(tf), if tf, v='on'; else, v='off'; end, end
end
