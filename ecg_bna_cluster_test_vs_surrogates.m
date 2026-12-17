function [significance, cluster_T] = ecg_bna_cluster_test_vs_surrogates(sur, obsmean, cfg)
%ECG_BNA_CLUSTER_TEST_VS_SURROGATES  Cluster test vs jitter surrogates (per site).
%
%   [significance, cluster_T] = ecg_bna_cluster_test_vs_surrogates(sur, obsmean, cfg)
%
%   sur      - [n_perm x (freq x) time] surrogate means
%   obsmean  - observed mean, same trailing dimensions as squeeze(sur(1,:,:))
%
%   Parametric z vs surrogate mean/std; cluster-forming at |z| > zThreshold;
%   each observed cluster tested against the per-shuffle max cluster mass null.

if nargin < 3
    cfg = struct();
end
cl = cfg.cluster;

clusterthreshold = cl.alpha;
minsize = cl.minsize;
zThreshold = cl.z_threshold;

n_sur = size(sur, 1);
s_ix = 1:n_sur;

est_mean = squeeze(mean(sur, 1));
est_std = squeeze(std(sur, 0, 1));

max_pos_null = zeros(n_sur, 1);
min_neg_null = zeros(n_sur, 1);
for s = s_ix
    dat_s = squeeze(sur(s, :, :));
    T_map = (dat_s - est_mean) ./ est_std;
    [max_pos_null(s), min_neg_null(s)] = local_max_cluster_stats(T_map, zThreshold, minsize);
end

T_map = (squeeze(obsmean) - est_mean) ./ est_std;

[pos_clusters, sumTpos, neg_clusters, sumTneg] = local_observed_clusters(T_map, zThreshold, minsize);

p_values_pos = zeros(1, numel(sumTpos));
for i = 1:numel(sumTpos)
    p_values_pos(i) = mean(max_pos_null >= sumTpos(i));
end

p_values_neg = zeros(1, numel(sumTneg));
for i = 1:numel(sumTneg)
    p_values_neg(i) = mean(min_neg_null <= sumTneg(i));
end

sigpixpos = vertcat(pos_clusters.PixelIdxList{p_values_pos < clusterthreshold});
sigpixneg = vertcat(neg_clusters.PixelIdxList{p_values_neg < clusterthreshold});

significance = zeros(size(obsmean));
significance(sigpixpos) = 1;
significance(sigpixneg) = -1;

cluster_T = [sumTpos(p_values_pos < clusterthreshold), sumTneg(p_values_neg < clusterthreshold)];
end

function [max_pos, min_neg] = local_max_cluster_stats(T_map, zThreshold, minsize)
sigpos = T_map > zThreshold;
signeg = T_map < -zThreshold;
CCpos = bwconncomp(sigpos);
CCneg = bwconncomp(signeg);
CCpos = local_drop_small_clusters(CCpos, minsize);
CCneg = local_drop_small_clusters(CCneg, minsize);
sumTpos = cellfun(@(x) sum(T_map(x)), CCpos.PixelIdxList);
sumTneg = cellfun(@(x) sum(T_map(x)), CCneg.PixelIdxList);
if isempty(sumTpos)
    max_pos = 0;
else
    max_pos = max(sumTpos);
end
if isempty(sumTneg)
    min_neg = 0;
else
    min_neg = min(sumTneg);
end
end

function [pos_clusters, sumTpos, neg_clusters, sumTneg] = local_observed_clusters(T_map, zThreshold, minsize)
sigpos = T_map > zThreshold;
signeg = T_map < -zThreshold;
pos_clusters = bwconncomp(sigpos);
neg_clusters = bwconncomp(signeg);
pos_clusters = local_drop_small_clusters(pos_clusters, minsize);
neg_clusters = local_drop_small_clusters(neg_clusters, minsize);
sumTpos = cellfun(@(x) sum(T_map(x)), pos_clusters.PixelIdxList);
sumTneg = cellfun(@(x) sum(T_map(x)), neg_clusters.PixelIdxList);
[sumTpos, oi] = sort(sumTpos, 'descend');
pos_clusters.PixelIdxList = pos_clusters.PixelIdxList(oi);
[sumTneg, oi] = sort(sumTneg, 'ascend');
neg_clusters.PixelIdxList = neg_clusters.PixelIdxList(oi);
end

function CC = local_drop_small_clusters(CC, minsize)
numPix = cellfun(@numel, CC.PixelIdxList);
CC.PixelIdxList(numPix < minsize) = [];
end