function sty = plot_cfg()
% PLOT_CFG Unified publication-grade styling and dual EPS/PNG exporter for IJBC-D-26-00572.
%
% Resolves Reviewer #1 Comment (12) by enforcing strict visual consistency across all
% core manuscript figures (Figs. 2-6) and new simulation figures (ablation, sensitivity,
% baseline comparison):
%   - Unified serif typography (Times New Roman) and hierarchical font sizing
%   - Colorblind-friendly Okabe-Ito palette
%   - Perceptually uniform 'parula' colormap (strictly replacing legacy 'jet')
%   - Uniform legend, grid, axis, and colorbar styling
%   - Non-interactive batch figure creation (Visible='off') and dual export
%     to vector .eps + 600 dpi .png under results/figures/

sty = struct();

%% Typography
sty.fontName    = 'Times New Roman';
sty.fsAxis      = 11;    % Tick labels
sty.fsLabel     = 13;    % Axis labels (x, y, z)
sty.fsTitle     = 13;    % Panel / figure titles
sty.fsLegend    = 10;    % Legend entries
sty.fsAnnot     = 10;    % Callout text annotations
sty.fsColorbar  = 10;    % Colorbar ticks & label

%% Line & Marker Geometry
sty.lwMain      = 2.0;   % Primary trajectory curves
sty.lwSub       = 1.7;   % Comparison / ablation curves
sty.lwRef       = 1.25;  % Equilibrium & threshold reference lines
sty.lwAxis      = 0.9;   % Axes box line width
sty.msMarker    = 6.5;   % Standard marker size

%% Colorblind-Friendly Okabe-Ito Publication Palette
sty.col = struct();
sty.col.blue     = [0.000, 0.447, 0.698];  % #0072B2 — Full decoupled SEIQRM / primary curve
sty.col.vermil   = [0.835, 0.369, 0.000];  % #D55E00 — No-media (k=0) / Cao baseline / secondary branch
sty.col.green    = [0.000, 0.620, 0.451];  % #009E73 — No-delay (tau=0) / Chang baseline (eta=0)
sty.col.purple   = [0.800, 0.475, 0.655];  % #CC79A7 — Mean-matched ODE / auxiliary variant
sty.col.sky      = [0.337, 0.706, 0.914];  % #56B4E9 — Chang baseline with relapse (eta>0)
sty.col.amber    = [0.902, 0.624, 0.000];  % #E69F00 — Critical point / threshold highlight
sty.col.slate    = [0.220, 0.220, 0.220];  % #383838 — Reference lines / equilibrium dashes
sty.col.gray     = [0.550, 0.550, 0.550];  % #8C8C8C — Secondary grid / jump markers
sty.col.grid     = [0.840, 0.840, 0.840];  % Subtle grid line color

%% Colormap & Export Resolution
sty.cmapName    = 'parula';
sty.dpiPng      = 600;
sty.dpiEps3D    = 600;   % High-res fallback for dense 3D surface EPS files

%% Standard Figure Dimensions [width_px, height_px]
sty.sizeSingle  = [560, 420];    % Individual Figs 2, 5, 6 panels
sty.sizeWide1x2 = [1040, 430];   % 1x2 side-by-side panels (Fig 4, Ablation)
sty.sizeGrid2x2 = [1060, 820];   % 2x2 multi-panel figures (Heatmaps, Baseline)
sty.sizeWide1x3 = [1320, 420];   % 1x3 panels (Sensitivity OAT + LHS + PRCC)

%% Output Directory (strictly relative to repository root)
thisDir = fileparts(mfilename('fullpath'));
if isempty(thisDir), thisDir = pwd; end
sty.figDir = fullfile(thisDir, 'results', 'figures');
if ~exist(sty.figDir, 'dir')
    mkdir(sty.figDir);
end

%% Attached Helper Function Handles
sty.new_fig      = @(wh) new_pub_figure(wh, sty);
sty.style_ax     = @(ax, is3d) style_pub_axes(ax, is3d, sty);
sty.style_legend = @(lgd) style_pub_legend(lgd, sty);
sty.style_cb     = @(cb, lbl) style_pub_colorbar(cb, lbl, sty);
sty.pad_ylim     = @pad_ylim_clean;
sty.blend_white  = @blend_with_white;
sty.export_fig   = @(fig, name, is3d) export_pub_figure(fig, name, is3d, sty);

end

%% ===================== Internal Helper Implementations =====================

function fig = new_pub_figure(wh, sty)
    if nargin < 1 || isempty(wh), wh = sty.sizeSingle; end
    fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', ...
                 'Position', [100, 100, wh(1), wh(2)], ...
                 'InvertHardcopy', 'off');
    set(fig, 'DefaultAxesFontName', sty.fontName, ...
             'DefaultTextFontName', sty.fontName, ...
             'DefaultLegendFontName', sty.fontName);
end

function style_pub_axes(ax, is3d, sty)
    if nargin < 2 || isempty(is3d), is3d = false; end
    set(ax, 'FontName', sty.fontName, ...
            'FontSize', sty.fsAxis, ...
            'LineWidth', sty.lwAxis, ...
            'Box', 'on', ...
            'XGrid', 'on', 'YGrid', 'on', ...
            'GridColor', sty.col.grid, ...
            'GridAlpha', 0.75, ...
            'Layer', 'top');
    if is3d
        set(ax, 'ZGrid', 'on', 'TickDir', 'in');
    else
        set(ax, 'TickDir', 'out');
    end
end

function style_pub_legend(lgd, sty)
    if isempty(lgd) || ~isvalid(lgd), return; end
    set(lgd, 'FontName', sty.fontName, ...
             'FontSize', sty.fsLegend, ...
             'Box', 'on', ...
             'Color', [1, 1, 1], ...
             'EdgeColor', [0.78, 0.78, 0.78], ...
             'LineWidth', 0.6);
end

function style_pub_colorbar(cb, lbl, sty)
    if isempty(cb) || ~isvalid(cb), return; end
    set(cb, 'FontName', sty.fontName, ...
            'FontSize', sty.fsColorbar, ...
            'LineWidth', 0.8);
    if nargin >= 2 && ~isempty(lbl)
        cb.Label.String   = lbl;
        cb.Label.FontName = sty.fontName;
        cb.Label.FontSize = sty.fsLabel - 1;
    end
end

function yl = pad_ylim_clean(y, lower_zero)
    if nargin < 2, lower_zero = false; end
    y = y(isfinite(y));
    if isempty(y)
        yl = [0, 1];
        return;
    end
    ymin = min(y);
    ymax = max(y);
    span = ymax - ymin;
    if span < 1e-12
        span = max(abs(ymax), 1.0) * 0.1;
    end
    lo = ymin - 0.08 * span;
    hi = ymax + 0.10 * span;
    if lower_zero
        lo = max(0.0, lo);
        if ymin <= 0.02 * ymax
            lo = -0.03 * span;
        end
    end
    yl = [lo, hi];
end

function rgb_out = blend_with_white(rgb, alpha_tint)
% BLEND_WITH_WHITE Compute opaque pastel RGB equivalent of alpha transparency over white.
% Guarantees crisp vector EPS export without PostScript alpha-channel rasterization artifacts.
    rgb_out = alpha_tint * rgb + (1.0 - alpha_tint) * [1, 1, 1];
end

function paths = export_pub_figure(fig, figName, is3d, sty)
    if nargin < 3 || isempty(is3d), is3d = false; end
    basePath = fullfile(sty.figDir, figName);
    epsPath  = [basePath, '.eps'];
    pngPath  = [basePath, '.png'];

    % Ensure consistent white background on export
    set(fig, 'Color', 'w');

    % 1) High-resolution PNG preview (600 dpi)
    exportgraphics(fig, pngPath, 'Resolution', sty.dpiPng, 'BackgroundColor', 'white');

    % 2) Vector EPS (for 2D plots) or high-res EPS (for dense 3D shaded surfaces)
    wPrev = warning('off', 'MATLAB:print:ContentTypeImageSuggested');
    cleanupWarn = onCleanup(@() warning(wPrev)); %#ok<NASGU>
    if is3d
        exportgraphics(fig, epsPath, 'ContentType', 'image', 'Resolution', sty.dpiEps3D, ...
                       'BackgroundColor', 'white');
    else
        exportgraphics(fig, epsPath, 'ContentType', 'vector', 'BackgroundColor', 'white');
    end

    paths = struct('eps', epsPath, 'png', pngPath);
end
