function [mean_diff, significance, t_map] = ecg_bna_cluster_test_two_sample(c1, c2, pairedorunpaired, cfg)
%ECG_BNA_CLUSTER_TEST_TWO_SAMPLE  Cluster permutation test for two stacks.
%
%   [mean_diff, significance, t_map] = ecg_bna_cluster_test_two_sample(c1, c2, mode, cfg)
%
%   c1, c2 - [n1 x (freq x) time] and [n2 x ...] data stacks. First dimension is
%            the unit resampled under the null (triggers within site, or sites
%            at population level).
%   pairedorunpaired - 'paired' (sign-flip on c1-c2) or 'unpaired' (label shuffle).

if nargin < 4
    cfg = struct();
end
cl = cfg.cluster;
numPermutation = cl.n_perm;
pthreshold = cl.p_threshold;
clusterthreshold = cl.alpha;

n1 = size(c1, 1);
n2 = size(c2, 1);

switch pairedorunpaired
    case 'paired'
        c_all = c1 - c2;
    case 'unpaired'
        c_all = [c1; c2];
    otherwise
        error('ecg_bna_cluster_test_two_sample:mode', ...
            'pairedorunpaired must be ''paired'' or ''unpaired''.');
end

T_pos = zeros(1, numPermutation);
T_neg = zeros(1, numPermutation);

for s = 1:numPermutation
    switch pairedorunpaired
        case 'paired'
            inverseindexes = repmat((randi(2, 1, size(c_all, 1)) - 1.5)' * 2, ...
                [1, size(c_all, 2), size(c_all, 3)]);
            realRtmp = c_all .* inverseindexes;
            [~, P] = ttest(realRtmp);
            mean_diff = mean(realRtmp, 1);
            stderr_diff = std(c_all, 0, 1) / sqrt(size(c_all, 1));

        case 'unpaired'
            N_total = size(c_all, 1);
            [~, six] = sort(randn(1, N_total));
            ix1 = six(1:n1);
            ix2 = six(n1 + 1:end);
            [~, P] = ttest2(c_all(ix1, :, :), c_all(ix2, :, :));
            mean_diff = mean(c_all(ix1, :, :), 1) - mean(c_all(ix2, :, :), 1);
            stderr_diff = sqrt(var(c_all(ix1, :, :), 0, 1) / n1 + var(c_all(ix2, :, :), 0, 1) / n2);
    end

    P = squeeze(P);
    t_map = squeeze(mean_diff ./ (stderr_diff + eps));

    pos_thresh = (P < pthreshold) & t_map > 0;
    neg_thresh = (P < pthreshold) & t_map < 0;

    pos_clusters = bwconncomp(pos_thresh);
    neg_clusters = bwconncomp(neg_thresh);

    sumTpos = cellfun(@(x) sum(t_map(x)), pos_clusters.PixelIdxList);
    sumTneg = cellfun(@(x) sum(t_map(x)), neg_clusters.PixelIdxList);
    T_pos(s) = max([sumTpos, 0]);
    T_neg(s) = min([sumTneg, 0]);
end

switch pairedorunpaired
    case 'paired'
        [~, P] = ttest(c_all);
        mean_diff = mean(c1 - c2, 1);
        stderr_diff = std(c1 - c2, 0, 1) / sqrt(size(c1, 1));

    case 'unpaired'
        [~, P] = ttest2(c1, c2);
        mean_diff = mean(c1, 1) - mean(c2, 1);
        stderr_diff = sqrt(var(c1, 0, 1) / n1 + var(c2, 0, 1) / n2);
end

P = squeeze(P);
t_map = squeeze(mean_diff ./ (stderr_diff + eps));

pos_thresh = (P < pthreshold) & t_map > 0;
neg_thresh = (P < pthreshold) & t_map < 0;

pos_clusters = bwconncomp(pos_thresh);
neg_clusters = bwconncomp(neg_thresh);

sumTpos = cellfun(@(x) sum(t_map(x)), pos_clusters.PixelIdxList);
sumTneg = cellfun(@(x) sum(t_map(x)), neg_clusters.PixelIdxList);

p_values_pos = zeros(1, numel(sumTpos));
for i = 1:numel(sumTpos)
    p_values_pos(i) = mean(T_pos >= sumTpos(i));
end

p_values_neg = zeros(1, numel(sumTneg));
for i = 1:numel(sumTneg)
    p_values_neg(i) = mean(T_neg <= sumTneg(i));
end

sigpixpos = vertcat(pos_clusters.PixelIdxList{p_values_pos < clusterthreshold});
sigpixneg = vertcat(neg_clusters.PixelIdxList{p_values_neg < clusterthreshold});

significance = zeros(size(t_map));
significance(sigpixpos) = 1;
significance(sigpixneg) = -1;
end