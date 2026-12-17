function clim = ecg_bna_tfr_clim_aggregate(measure, collims, varargin)
%ECG_BNA_TFR_CLIMAGGREGATE  Shared CLim across panels (Summary_Figures / Fig2 rules).
%
%   collims — cell of numeric panels and/or 1x2 [min max] vectors.
%   Name/value:
%     'PlotMethod' — 'normalized' (default), 'observed', 'surrogate'
%     'Style' — 'summary' (BWR diverging, default), 'fig2' (jet), 'site' (BWR)

p = inputParser;
addParameter(p, 'PlotMethod', 'normalized');
addParameter(p, 'Style', 'summary');
parse(p, varargin{:});
style = lower(p.Results.Style);
plot_method = lower(p.Results.PlotMethod);

lims = local_collect_limits(collims);
if isempty(lims)
    if strcmp(measure, 'itpc') && strcmp(style, 'summary')
        clim = [-1, 1];
    else
        clim = [0, 1];
    end
    return;
end

minv = min(lims(:, 1));
maxv = max(lims(:, 2));

switch lower(measure)
    case 'pow'
        if strcmp(plot_method, 'normalized') || strcmp(style, 'summary')
            M = max(abs([minv, maxv]));
            if M == 0 || isnan(M), M = 1; end
            clim = [-M, M];
        else
            hi = max(maxv, 0);
            if hi == 0 || isnan(hi), hi = 1; end
            clim = [0, hi];
        end
    case 'itpc'
        if strcmp(plot_method, 'normalized')
            % z-score / difference maps are signed (same as pow normalized)
            M = max(abs([minv, maxv]));
            if M == 0 || isnan(M), M = 1; end
            clim = [-M, M];
        elseif strcmp(style, 'summary')
            hi = max(maxv, 1);
            if isnan(hi), hi = 1; end
            clim = [-1, hi];
        else
            hi = max(maxv, 0);
            if hi == 0 || isnan(hi), hi = 1; end
            clim = [0, hi];
        end
    otherwise
        clim = [minv, maxv];
end
end

function lims = local_collect_limits(collims)
lims = zeros(0, 2);
if isempty(collims)
    return;
end
if isnumeric(collims) && isequal(size(collims), [1, 2])
    collims = {collims};
end
if ~iscell(collims)
    collims = {collims};
end
for k = 1:numel(collims)
    item = collims{k};
    if isnumeric(item) && numel(item) == 2 && isvector(item)
        lims(end + 1, :) = item(:)'; %#ok<AGROW>
    elseif isnumeric(item)
        lims(end + 1, :) = ecg_bna_tfr_collim(item); %#ok<AGROW>
    end
end
end