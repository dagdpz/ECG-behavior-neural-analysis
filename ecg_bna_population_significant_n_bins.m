function p = ecg_bna_population_significant_n_bins(in)
%ECG_BNA_POPULATION_SIGNIFICANT_N_BINS  Paired pre/post bin counts per feature.
% in is [feature x time x sites]. Time is dim 2 (same layout as the site maps).

in = abs(in);
bins1 = 16:26;
bins2 = 37:47;
nF = size(in, 1);
p = nan(nF, 1);
if size(in, 2) < bins2(end)
    return
end
for f = 1:nF
    n_before = squeeze(sum(in(f, bins1, :), 2));
    n_after = squeeze(sum(in(f, bins2, :), 2));
    p(f) = signrank(n_after - n_before);
end
end
