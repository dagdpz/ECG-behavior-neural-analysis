function p = ecg_bna_population_significant_n_bins(in, time)
%ECG_BNA_POPULATION_SIGNIFICANT_N_BINS  Paired pre/post bin counts per feature.
%   in   - [feature x time x sites]
%   time - 1 x T axis (s); pre = time<0, post = time>0

in = abs(in);
nF = size(in, 1);
p = nan(nF, 1);

bins1 = find(time < 0);
bins2 = find(time > 0);
if isempty(bins1) || isempty(bins2)
    return
end

for f = 1:nF
    n_before = squeeze(sum(in(f, bins1, :), 2));
    n_after = squeeze(sum(in(f, bins2, :), 2));
    if numel(n_before) < 2
        continue
    end
    p(f) = signrank(n_after - n_before);
end
end
