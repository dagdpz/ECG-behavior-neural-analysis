function [mean_diff, significance, t_map] = ecg_bna_cluster_test_two_sample_circular(c1, c2, cfg)
%ECG_BNA_CLUSTER_TEST_TWO_SAMPLE_CIRCULAR  ITPC-style contrast via trigger label shuffle.
%
%   c1, c2 - complex [n1 x n_freq x n_time], [n2 x ...]: mean analytic phasor per
%            trigger and time bin. Stat per pixel: |mean(c1)| - |mean(c2)| (resultant).
%   Unpaired shuffle of triggers; cluster max on summed positive/negative stat maps.

if nargin < 3
    cfg = struct();
end
cl = cfg.cluster;
numPermutation = cl.n_perm;
pthreshold = cl.p_threshold;
clusterthreshold = cl.alpha;

c1 = single(c1);
c2 = single(c2);
n1 = size(c1, 1);
n2 = size(c2, 1);
c_pool = cat(1, c1, c2);

R1 = squeeze(abs(mean(c1, 1, 'omitnan')));
R2 = squeeze(abs(mean(c2, 1, 'omitnan')));
t_map = single(R1 - R2);
mean_diff = t_map;

T_hist = zeros([size(t_map), numPermutation], 'single');
T_pos = zeros(numPermutation, 1);
T_neg = zeros(numPermutation, 1);

for s = 1:numPermutation
    ix = randperm(n1 + n2);
    g1 = c_pool(ix(1:n1), :, :);
    g2 = c_pool(ix(n1 + 1:end), :, :);
    Tp = squeeze(abs(mean(g1, 1, 'omitnan')) - abs(mean(g2, 1, 'omitnan')));
    T_hist(:, :, s) = Tp;

    pos_thresh = Tp > 0;
    neg_thresh = Tp < 0;
    CCp = bwconncomp(pos_thresh);
    CCn = bwconncomp(neg_thresh);
    if CCp.NumObjects > 0
        sumTpos = cellfun(@(x) sum(Tp(x)), CCp.PixelIdxList);
        T_pos(s) = max(sumTpos);
    end
    if CCn.NumObjects > 0
        sumTneg = cellfun(@(x) sum(Tp(x)), CCn.PixelIdxList);
        T_neg(s) = min(sumTneg);
    end
end

p_pos = mean(T_hist >= t_map, 3);
p_neg = mean(T_hist <= t_map, 3);
p_pos(t_map <= 0) = 1;
p_neg(t_map >= 0) = 1;

pos_thresh = (p_pos < pthreshold) & (t_map > 0);
neg_thresh = (p_neg < pthreshold) & (t_map < 0);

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

significance = zeros(size(t_map), 'like', t_map);
if ~isempty(sigpixpos)
    significance(sigpixpos) = 1;
end
if ~isempty(sigpixneg)
    significance(sigpixneg) = -1;
end
end