function cb = ecg_bna_apply_tfr_colormap(ax, measure, clim, varargin)
%ECG_BNA_APPLY_TFR_COLORMAP  Apply colormap + CLim (+ optional colorbar).
%
%   Pow/ITPC colormap (summary/site):
%     observed, surrogate — nonnegative only; white (0) -> red (max), no blue.
%     normalized — signed (blue = negative, white = 0, red = positive).
%   Style 'fig2' — jet (legacy montage scaling).
%
%   'PlotMethod' — 'normalized' | 'observed' | 'surrogate' (recommended).
%       If omitted, signed map is inferred from CLim(1) < 0.
%   'ItpcColorbarTicks' true — Fig5-style tick labels on log-display ITPC.

p = inputParser;
addParameter(p, 'Style', 'summary');
addParameter(p, 'PlotMethod', '');
addParameter(p, 'Colorbar', false);
addParameter(p, 'ColorbarTitle', '');
addParameter(p, 'ColorbarLocation', 'eastoutside');
addParameter(p, 'ColorbarOffset', [0.05 0 0 0]);
addParameter(p, 'ItpcColorbarTicks', false);
parse(p, varargin{:});

style = p.Results.Style;
cm = local_tfr_colormap(measure, style, clim, p.Results.PlotMethod);
colormap(ax, cm);
set(ax, 'CLim', clim);

cb = [];
if ~p.Results.Colorbar
    return;
end

if strcmpi(p.Results.ColorbarLocation, 'eastoutside')
    cb = colorbar(ax, 'eastoutside');
else
    cb = colorbar(ax, 'peer', ax);
end
if ~isempty(p.Results.ColorbarTitle)
    set(get(cb, 'title'), 'string', p.Results.ColorbarTitle, 'fontsize', 8);
end
pos = get(cb, 'position');
set(cb, 'position', pos + p.Results.ColorbarOffset);

if p.Results.ItpcColorbarTicks && strcmpi(measure, 'itpc') && strcmpi(style, 'summary')
    [tick_pos, tick_labels] = local_itpc_colorbar_ticks(clim(2));
    cb.Ticks = tick_pos;
    cb.TickLabels = tick_labels;
end
end

function cm = local_tfr_colormap(measure, style, clim, plot_method)
n = 256;
style = lower(style);
measure = lower(measure);
plot_method = lower(strtrim(char(plot_method)));

switch style
    case {'summary', 'site'}
        base = local_blue_white_red_colormap(n);
        signed_map = strcmp(plot_method, 'normalized');
        if ~signed_map && isempty(plot_method) && numel(clim) == 2 && clim(1) < 0
            signed_map = true;
        end
        if signed_map
            cm = base;
        else
            % observed / surrogate: pow & ITPC are nonnegative
            c_lim = clim(2);
            if isempty(c_lim) || isnan(c_lim) || c_lim <= 0
                c_lim = 1;
            end
            offset = min(127, max(1, round(128 / c_lim)));
            cm = base(max(1, 128 - offset):end, :);
        end
    case 'fig2'
        if strcmp(measure, 'pow')
            cm = jet(128);
        else
            cm = jet(255);
            cm = cm(128:end, :);
        end
    otherwise
        error('ecg_bna_apply_tfr_colormap:UnknownStyle', 'Style must be summary, site, or fig2.');
end
end

function cm = local_blue_white_red_colormap(n)
% Diverging map for symmetric CLim: negative -> blue, 0 -> white, positive -> red.
blue = [0, 0, 1];
white = [1, 1, 1];
red = [1, 0, 0];
t = linspace(0, 1, n)';
cm = zeros(n, 3);
low = t <= 0.5;
cm(low, :) = (1 - 2 * t(low)) .* blue + (2 * t(low)) .* white;
cm(~low, :) = (1 - 2 * (t(~low) - 0.5)) .* white + (2 * (t(~low) - 0.5)) .* red;
end

function [tick_pos, tick_labels] = local_itpc_colorbar_ticks(c_lim)
orig_ticks = [-1, 0, 1];
if c_lim > 1
    max_power = floor(c_lim - 1);
    orig_ticks = [orig_ticks, 2.^(1:max_power)];
end
tick_pos = ecg_bna_tfr_itpc_log_display(orig_ticks);
valid = tick_pos >= -1 - 1e-6 & tick_pos <= c_lim + 1e-6;
tick_pos = tick_pos(valid);
orig_ticks = orig_ticks(valid);
[tick_pos, sort_ix] = sort(tick_pos);
tick_labels = arrayfun(@num2str, orig_ticks(sort_ix), 'UniformOutput', false);
end