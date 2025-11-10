function rod_heatmap(zc, a, A, varargin)
% ROD_HEATMAP  Side view of a tapered dielectric rod.
%   Each disk (between adjacent z-centers) is drawn as a filled patch
%   with height ±a_n and colored by |A_n| (linear or dB).
%
%   rod_heatmap(zc, a, A)            % default: linear, normalized
%   rod_heatmap(..., 'Scale','linear'|'dB', 'Normalize',true|false, ...
%                      'Colormap', cmap, 'Outline', true|false, ...
%                      'Filename', "custom_name.svg")
%
% Inputs:
%   zc : [N×1] or [1×N] disk centers (m)
%   a  : [N×1] or [1×N] disk radii (m)
%   A  : [N×1] complex MoM weights
%
% Options:
%   'Scale'     : 'linear' (default) or 'dB'
%   'Normalize' : true (default)
%   'Colormap'  : colormap handle or name (default 'turbo' if available)
%   'Outline'   : overlay rod outline (default true)
%   'Filename'  : optional export name, saved to Desktop/plots/
%
% Reads `profile` and `lambda0` from base workspace (if available).

% ---------- parse inputs ----------
isCharOrString = @(s) ischar(s) || (exist('isstring','builtin') && isstring(s));
p = inputParser;
p.addParameter('Scale','linear',isCharOrString);
p.addParameter('Normalize',true,@(x)islogical(x)&&isscalar(x));
p.addParameter('Colormap',[],@(c) true);
p.addParameter('Outline',true,@(x)islogical(x)&&isscalar(x));
p.addParameter('Filename','rod_heatmap.svg',isCharOrString);
p.parse(varargin{:});
opt = p.Results;

zc = zc(:); a = a(:); A = A(:);
N = numel(zc);
if numel(a)~=N || numel(A)~=N
    error('zc, a, and A must have the same length (N disks).');
end

% ---------- compute disk edges (handles nonuniform spacing) ----------
ze = zeros(N+1,1);
if N==1
    error('Need at least 2 disks to infer edges.');
else
    dzm = diff(zc);
    ze(1)     = zc(1) - 0.5*dzm(1);
    ze(2:N)   = zc(1:N-1) + 0.5*dzm;
    ze(N+1)   = zc(N) + 0.5*dzm(end);
end
zmin = ze(1);
zmax = ze(end);

% ---------- color values ----------
amp = abs(A);
sc = opt.Scale; if ~ischar(sc), sc = char(sc); end
switch lower(sc)
    case 'linear'
        cvals = amp;
        clabel = '|A_n|';
        if opt.Normalize
            denom = max(cvals); if denom==0, denom=1; end
            cvals = cvals ./ denom;
            clims = [0 1];
            clabel = '|A_n| / max';
        else
            clims = [min(cvals) max(cvals)];
            if diff(clims)==0, clims = [0 1]; end
        end
    case 'db'
        cvals = 20*log10(amp + eps);
        clabel = '|A_n| (dB)';
        if opt.Normalize
            cvals = cvals - max(cvals);
            clims = [min(cvals) 0];
            clabel = '|A_n| (dB rel. max)';
        else
            clims = [min(cvals) max(cvals)];
            if diff(clims)==0, clims = [-60 0]; end
        end
    otherwise
        error('Scale must be ''linear'' or ''dB''.');
end

% ---------- set colormap ----------
if isempty(opt.Colormap)
    if exist('turbo','file')
        cmap = turbo(256);
    else
        cmap = parula(256);
    end
elseif ischar(opt.Colormap) || (exist('isstring','builtin') && isstring(opt.Colormap))
    cmap = feval(char(opt.Colormap),256);
else
    cmap = opt.Colormap;
end

% ---------- draw patches ----------
fig = figure; 
set(fig, 'Renderer', 'painters');   % <--- add this
hold on;

for n = 1:N
    z1 = ze(n); z2 = ze(n+1);
    r  = a(n);
    X = [z1 z2 z2 z1];
    Y = [ r  r -r -r];
    patch('XData',X,'YData',Y,'CData',cvals(n), ...
          'FaceColor','flat','EdgeColor','none');
end
colormap(cmap); caxis(clims);
cb = colorbar; ylabel(cb, clabel);

% ---------- optional outline ----------
if opt.Outline
    Ztop = reshape([ze(1:end-1) ze(2:end)]', [], 1);
    Atop = reshape([a a]' , [], 1);
    plot(Ztop,  Atop, 'k-', 'LineWidth', 1.0);
    plot(Ztop, -Atop, 'k-', 'LineWidth', 1.0);
end

% ---------- labels & title ----------
xlabel('z');                % we’ll customize tick labels below
ylabel('radius (m)');

prof = '';
if evalin('base','exist(''profile'',''var'')')
    prof = evalin('base','profile');
    if exist('isstring','builtin') && isstring(prof), prof = char(prof); end
end
if ~isempty(prof)
    title(sprintf('|A| heatmap — Radial profile: %s', prof));
else
    title('|A| heatmap');
end

axis tight; box on;
amax = max(abs(a)); if amax==0, amax=1; end
ylim(1.5*[-amax amax]);
set(gca,'Layer','top'); grid on;

% ---------- z-axis ticks in multiples of lambda0 ----------
use_lambda = false;
if evalin('base','exist(''lambda0'',''var'')')
    lambda0 = evalin('base','lambda0');
    if isnumeric(lambda0) && isscalar(lambda0) && lambda0 > 0 && isfinite(lambda0)
        use_lambda = true;
    end
end

if use_lambda
    ax = gca;
    % integer n range whose n*lambda0 falls within [zmin, zmax]
    n_start = ceil((zmin)/lambda0);
    n_end   = floor((zmax)/lambda0);

    n_int = n_start:n_end;                        % may be empty if very short rod
    xticks_vals = n_int * lambda0;

    % include final zmax tick if it is not already an integer multiple
    tol = max(1e-9, 1e-9*lambda0);               % absolute or relative tiny tolerance
    if isempty(xticks_vals)
        need_final = true;
    else
        need_final = all(abs(zmax - xticks_vals) > tol);
    end
    if need_final
        xticks_vals = [xticks_vals, zmax];
    end

    % Build labels: integer multiples as "n\lambda_0"; final z as fractional if needed
    xticklabels_cell = cell(1, numel(xticks_vals));
    for k = 1:numel(xticks_vals)
        val = xticks_vals(k);
        n_val = val / lambda0;
        if abs(n_val - round(n_val)) < 1e-9     % integer n
            xticklabels_cell{k} = sprintf('%d\\lambda_0', round(n_val));
        else                                    % fractional n for final tick
            xticklabels_cell{k} = sprintf('%.3g\\lambda_0', n_val);
        end
    end

    set(ax, 'XTick', xticks_vals, 'XTickLabel', xticklabels_cell);
    % Keep x-limits tight to drawn extent
    xlim([zmin zmax]);
else
    % leave in meters; small heads-up for you in the console
    fprintf('[rod_heatmap] Note: base variable lambda0 not found or invalid; z-axis left in meters.\n');
end

% ---------- export to Desktop/plots ----------
userDesktop = getenv('USERPROFILE');
if isempty(userDesktop)
    userDesktop = getenv('HOME');  % macOS/Linux
end
exportDir = fullfile(userDesktop,'Desktop','plots');
if ~exist(exportDir,'dir')
    mkdir(exportDir);
end

fname = char(opt.Filename);
[~,~,ext] = fileparts(fname);
if isempty(ext)
    fname = [fname '.svg'];
end
outFile = fullfile(exportDir, fname);

print(fig, outFile, '-vector', '-dsvg');   % <--- add -painters
fprintf('Exported heatmap to: %s\n', outFile);

end
