function M = ecg_bna_stack_site_maps(s)
%ECG_BNA_STACK_SITE_MAPS  Stack per-site [F x T] maps into [nSites x F x T].
% Evoked maps are [1 x T] and stay one row. A leftover leading singleton
% ([1 x F x T]) is squeezed first.

n = numel(s);
x0 = orient_map(s(1).mean);
M = nan(n, size(x0, 1), size(x0, 2));
for k = 1:n
    M(k, :, :) = orient_map(s(k).mean);
end
end

function x = orient_map(x)
x = squeeze(x);
if isvector(x)
    x = x(:)';
end
end