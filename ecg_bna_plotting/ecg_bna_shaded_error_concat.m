function ecg_bna_shaded_error_concat(ax, y, eb, events, lineProps, varargin)
%ECG_BNA_SHADED_ERROR_CONCAT  shadedErrorBar per concat segment (NaN-gap safe).
%
%   events — from ecg_bna_build_plot_time_events (.startsamples / .endsamples).
%   Optional name/value: 'HalfWin', 'GaussianKernel' — smooth within each segment only.

if nargin < 5 || isempty(lineProps)
    lineProps = {};
end

p = inputParser;
addParameter(p, 'HalfWin', []);
addParameter(p, 'GaussianKernel', []);
parse(p, varargin{:});
half_win = p.Results.HalfWin;
kernel = p.Results.GaussianKernel;
do_smooth = ~isempty(half_win) && ~isempty(kernel);

if nargin < 1 || isempty(ax) || ~ishandle(ax)
    ax = gca;
end
axes(ax); %#ok<LAXES>
hold(ax, 'on');

y = local_as_row(y);
eb = local_as_row(eb);

for seg = 1:numel(events.startsamples)
    ix = events.startsamples(seg):events.endsamples(seg);
    ys = y(ix);
    es = eb(ix);
    if do_smooth && numel(ix) > 2 * half_win + 1
        ys = local_smoothit(ys, half_win, kernel);
        es = local_smoothit(es, half_win, kernel);
    end
    shadedErrorBar(ix, ys, es, lineProps, 1);
end
end

function v = local_as_row(v)
if size(v, 1) > 1 && size(v, 2) == 1
    v = v.';
end
end

function out = local_smoothit(in, half_win, gaussian_kernel)
concat_input = cat(2, (in(:, half_win:-1:1)), in);
concat_input = cat(2, concat_input, (in(:, end:-1:end - half_win + 1)));
for k = 1:size(concat_input, 1)
    jnk(k, :) = conv(squeeze(concat_input(k, :)), gaussian_kernel, 'same');
end
out = jnk(:, half_win + 1:end - half_win);
end