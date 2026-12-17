function [obs, sur, perm_pow, perm_itpc, per_trigger] = ecg_bna_triggered_time_loop_analytic( ...
    signal, epoch_idx, w, bin_ts, n_time, n_stream, K_obs, store_per_trigger, store_phasor)
%ECG_BNA_TRIGGERED_TIME_LOOP_ANALYTIC  Binned maps for Morlet/Hilbert stacks.
%
% store_per_trigger - if true, per_trigger.pow/itpc are [K_obs x n_chan x n_time].
% store_phasor      - if true, per_trigger.phasor is complex [K_obs x n_chan x n_time]
%                     (mean analytic in bin); for circular ITPC condition tests.

if nargin < 8
    store_per_trigger = false;
end
if nargin < 9
    store_phasor = false;
end

n_chan = size(signal, 1);
n_perm = epoch_idx.P;

pow_mean = zeros(n_chan, n_time, 'single');
pow_std = zeros(n_chan, n_time, 'single');
pow_conf95 = zeros(2, n_chan, n_time, 'single');
itpc_mean = zeros(n_chan, n_time, 'single');
itpc_std = zeros(n_chan, n_time, 'single');
itpc_sterr = zeros(n_chan, n_time, 'single');
pha_mean = zeros(n_chan, n_time, 'single');

perm_pow = nan(n_perm, n_chan, n_time, 'single');
perm_itpc = nan(n_perm, n_chan, n_time, 'single');
perm_pha = nan(n_perm, n_chan, n_time, 'single');

if store_per_trigger || store_phasor
    per_trigger = struct();
    if store_per_trigger
        per_trigger.pow = nan(K_obs, n_chan, n_time, 'single');
        per_trigger.itpc = nan(K_obs, n_chan, n_time, 'single');
    end
    if store_phasor
        per_trigger.phasor = complex( ...
            nan(K_obs, n_chan, n_time, 'single'), nan(K_obs, n_chan, n_time, 'single'));
    end
else
    per_trigger = [];
end

for s = 1:n_time
    w_bin = w((s - 1) * bin_ts + (1:bin_ts));
    E_obs = ecg_bna_epoch_slice_at_bin(signal, epoch_idx.obs_idx, w_bin, n_stream);
    E_abs = abs(E_obs);

    pow_trig = mean(E_abs .^ 2, 3);
    if store_per_trigger
        per_trigger.pow(:, :, s) = single(permute(pow_trig, [2, 1]));
    end
    pow_mean(:, s) = single(mean(pow_trig, 2, 'omitnan')).';
    pow_std(:, s) = single(std(pow_trig, 0, 2, 'omitnan')).';
    pow_conf95(:, :, s) = single([prctile(pow_trig, 97.5, 2)'; prctile(pow_trig, 2.5, 2)']);

    mu = squeeze(mean(E_obs./E_abs, 2, 'omitnan'));
    if store_per_trigger
        mu_k = mean(E_obs ./ E_abs, 3, 'omitnan');
        per_trigger.itpc(:, :, s) = single(permute(abs(mu_k), [2, 1]));
    end
    if store_phasor
        z_k = mean(E_obs, 3, 'omitnan');
        per_trigger.phasor(:, :, s) = permute(single(z_k), [2, 1]);
    end
    itpc_mean(:, s) = mean(abs(mu), 2, 'omitnan');
    se_itpc = sqrt(-2 * log(max(abs(mu), eps('single'))));
    itpc_std(:, s) = mean(se_itpc, 2, 'omitnan');
    itpc_sterr(:, s) = itpc_std(:, s) / sqrt(max(K_obs, 1));
    pha_mean(:, s) = angle(mean(mu, 2, 'omitnan'));

    for p = 1:n_perm
        E_sur = ecg_bna_epoch_slice_at_bin(signal, epoch_idx.sur_idx(p, :), w_bin, n_stream);
        E_abs = abs(E_sur);
        perm_pow(p, :, s) = mean(mean(E_abs .^ 2, 3, 'omitnan'), 2, 'omitnan');
        mu_p = squeeze(mean(E_sur ./ E_abs, 2, 'omitnan'));
        perm_itpc(p, :, s) = mean(abs(mu_p), 2, 'omitnan');
        perm_pha(p, :, s) = angle(mean(mu_p, 2, 'omitnan'));
    end
end

obs = struct();
obs.pow = struct('mean', pow_mean, 'std', pow_std, 'conf95', pow_conf95);
obs.itpc = struct('mean', itpc_mean, 'std', itpc_std, 'sterr', itpc_sterr);
obs.pha = struct('mean', pha_mean, 'std', single(zeros(n_chan, n_time)));

sur = struct();
sur.pow = struct( ...
    'mean', single(squeeze(mean(perm_pow, 1, 'omitnan'))), ...
    'std', single(squeeze(std(perm_pow, 0, 1, 'omitnan'))), ...
    'conf95', single([squeeze(prctile(perm_pow, 97.5, 1)); squeeze(prctile(perm_pow, 2.5, 1))]));
sur.itpc = struct( ...
    'mean', single(squeeze(mean(perm_itpc, 1, 'omitnan'))), ...
    'std', single(squeeze(std(perm_itpc, 0, 1, 'omitnan'))));
sur.pha = struct( ...
    'mean', single(squeeze(mean(perm_pha, 1, 'omitnan'))), ...
    'std', single(squeeze(std(perm_pha, 0, 1, 'omitnan'))));
end