function [obs, sur, perm, per_trigger] = ecg_bna_triggered_time_loop_real( ...
    signal, epoch_idx, w, bin_ts, n_time, n_stream, store_per_trigger)
%ECG_BNA_TRIGGERED_TIME_LOOP_REAL  Binned epochs for raw (evoked) stream.
%
% store_per_trigger - if true, per_trigger is [K_obs x n_time] (not saved to disk).

if nargin < 7
    store_per_trigger = false;
end

n_perm = epoch_idx.P;
K_obs = epoch_idx.K;

obs_mean = zeros(1, n_time, 'single');
obs_std = zeros(1, n_time, 'single');
obs_conf95 = zeros(2, n_time, 'single');
n_ok_vec = zeros(1, n_time);
perm = nan(n_perm, n_time, 'single');
if store_per_trigger
    per_trigger = nan(K_obs, n_time, 'single');
else
    per_trigger = [];
end

for s = 1:n_time
    w_bin = w((s - 1) * bin_ts + (1:bin_ts));

    E_obs = ecg_bna_epoch_slice_at_bin(signal, epoch_idx.obs_idx, w_bin, n_stream);
    E_bin = mean(E_obs, 2, 'omitnan');
    if store_per_trigger
        per_trigger(:, s) = single(E_bin(:));
    end
    obs_mean(s) = single(mean(E_bin, 'omitnan'));
    obs_std(s) = single(std(E_bin, 0, 'omitnan'));
    obs_conf95(:, s) = single([prctile(E_bin, 97.5); prctile(E_bin, 2.5)]);
    n_ok_vec(s) = sum(~isnan(E_bin));

    for p = 1:n_perm
        E_sur = ecg_bna_epoch_slice_at_bin(signal, epoch_idx.sur_idx(p, :), w_bin, n_stream);
        perm(p, s) = mean(mean(E_sur));
    end
end

obs = struct( ...
    'mean', obs_mean, ...
    'std', obs_std, ...
    'sterr', single(obs_std ./ sqrt(max(n_ok_vec, 1))), ...
    'conf95', obs_conf95);

sur = struct();
sur.mean = single(mean(perm, 1, 'omitnan'));
sur.std = single(std(perm, 0, 1, 'omitnan'));
sur.conf95 = single([prctile(perm, 97.5, 1); prctile(perm, 2.5, 1)]);
end