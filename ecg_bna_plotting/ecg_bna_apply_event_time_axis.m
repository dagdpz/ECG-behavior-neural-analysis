function ecg_bna_apply_event_time_axis(arg1, arg2, varargin)
%ECG_BNA_APPLY_EVENT_TIME_AXIS  Event-relative x-axis or TFR frequency y-axis.
%
%   ecg_bna_apply_event_time_axis(ax, events, ylm, label_stp)
%   ecg_bna_apply_event_time_axis('tfr_frequency', ax, freq, frequency_bands, events)
%
%   label_stp — vertical offset for event name text (diff(ylm)/8 TFR, /10 evoked).

if (ischar(arg1) || isstring(arg1)) && strcmp(char(arg1), 'tfr_frequency')
    local_apply_tfr_frequency_axis(arg2, varargin{:});
    return;
end

ax = arg1;
events = arg2;
ylm = [];
label_stp = [];
if nargin >= 3
    ylm = varargin{1};
end
if nargin >= 4
    label_stp = varargin{2};
end

if ~isempty(ylm)
    ylim(ax, ylm);
end
if isempty(label_stp)
    ylm = ylim(ax);
    label_stp = diff(ylm) / 8;
end

axes(ax);
hold(ax, 'on');

for ei = 1:numel(events.onset)
    so = events.onset(ei);
    line(ax, [so so], ylim(ax), 'color', 'k', 'HandleVisibility', 'off');
    if ei <= numel(events.name)
        event_name = strrep(events.name{ei}, '_', ' ');
    else
        event_name = '';
    end
    ylm_now = ylim(ax);
    xl = xlim(ax);
    text(ax, so + 0.02 * diff(xl), ylm_now(1) + label_stp, event_name, ...
        'fontsize', 8, 'fontweight', 'bold');
end

set(ax, 'xtick', events.ticksamples);
tick_labels = arrayfun(@(x) sprintf('%g', x), events.ticks, 'UniformOutput', false);
set(ax, 'xticklabel', tick_labels, 'fontsize', 6);
if isfield(events, 'xlim_hi') && events.xlim_hi > 0.5
    x_hi = events.xlim_hi;
else
    x_hi = max(events.ticksamples) + 0.5;
end
set(ax, 'xlim', [0.5, x_hi]);
set(ax, 'TickDir', 'out');
end

function local_apply_tfr_frequency_axis(ax, freq, frequency_bands, events)
if nargin < 4
    events = [];
end

hold(ax, 'on');
fbandstart = unique(frequency_bands(:))';
fbandstart(fbandstart < min(freq)) = [];
fbandstart_idx = zeros(size(fbandstart));
for f = fbandstart
    f_idx = find(abs(freq - f) == min(abs(freq - f)), 1, 'first');
    if ~isempty(events) && isfield(events, 'startsamples') && ~isempty(events.startsamples)
        for seg = 1:numel(events.startsamples)
            x0 = events.startsamples(seg) - 0.5;
            x1 = events.endsamples(seg) - 0.5;
            line(ax, [x0 x1], [f_idx f_idx], 'color', 'k', 'linestyle', '--', ...
                'HandleVisibility', 'off');
        end
    else
        xl = xlim(ax);
        line(ax, xl, [f_idx f_idx], 'color', 'k', 'linestyle', '--', ...
            'HandleVisibility', 'off');
    end
    fbandstart_idx(fbandstart == f) = f_idx;
end

set(ax, 'YDir', 'normal', 'TickDir', 'out');
set(ax, 'ytick', fbandstart_idx, 'yticklabel', fbandstart);
set(ax, 'ylim', [0.5, numel(freq) + 0.5]);
end