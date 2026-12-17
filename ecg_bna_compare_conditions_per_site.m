function difference = ecg_bna_compare_conditions_per_site( ...
    stream, site_triggers, idxA, idxB, e, width_native, bin_ts, n_time_default, cfg, ...
    z_all, z_band, conds_A, conds_B)
%ECG_BNA_COMPARE_CONDITIONS_PER_SITE  Cluster test pooled condition groups (observed triggers).
%
% idxA, idxB — row vectors; triggers pooled within each group.
% conds_A / conds_B — site_triggers.condition(idxA|idxB) for map diffs.

idxA = idxA(:).';
idxB = idxB(:).';
ev_ref = site_triggers.condition(idxA(1)).event(e);
[w, n_time] = local_event_window(ev_ref, width_native, bin_ts, n_time_default, stream.native_sr);

n_stream = numel(stream.raw);
raw = stream.raw(:).';

epoch1 = local_pooled_epoch_index(site_triggers, idxA, e);
epoch2 = local_pooled_epoch_index(site_triggers, idxB, e);
K1 = epoch1.K;
K2 = epoch2.K;

significance = struct();
cluster_z_values = struct();
difference = struct();

%% Evoked (MUA or LFP)
[~, ~, ~, trig1_ev] = ecg_bna_triggered_time_loop_real(raw, epoch1, w, bin_ts, n_time, n_stream, true);
[~, ~, ~, trig2_ev] = ecg_bna_triggered_time_loop_real(raw, epoch2, w, bin_ts, n_time, n_stream, true);
stack1 = reshape(trig1_ev, K1, 1, n_time);
stack2 = reshape(trig2_ev, K2, 1, n_time);
[mean_diff, sig, ~] = ecg_bna_cluster_test_two_sample(stack1, stack2, 'unpaired', cfg);
difference.observed.evoked.mean = reshape(squeeze(mean_diff), 1, []);
difference.observed.evoked.std = reshape(sqrt(var(trig1_ev, 0, 1) + var(trig2_ev, 0, 1)), 1, []);
significance.evoked = sig;
cluster_z_values.evoked = [];

if strcmp(cfg.to_trigger, 'MUA')
    difference = local_finish_difference(difference, significance, cluster_z_values, conds_A(1).event(e), conds_B(1).event(e), K1, K2);
    return;
end


itpc_circ = logical(cfg.lfp.compare_itpc_circular);

%% TFR (Morlet)
[~, ~, ~, ~, pt1] = ecg_bna_triggered_time_loop_analytic(z_all, epoch1, w, bin_ts, n_time, n_stream, K1, true, itpc_circ);
[~, ~, ~, ~, pt2] = ecg_bna_triggered_time_loop_analytic(z_all, epoch2, w, bin_ts, n_time, n_stream, K2, true, itpc_circ);

[mean_diff, sig, ~] = ecg_bna_cluster_test_two_sample(pt1.pow, pt2.pow, 'unpaired', cfg);
difference.observed.pow.mean = squeeze(mean_diff);
significance.pow = sig;

difference.observed.itpc.mean = local_mean_obs_map(conds_A, e, 'itpc') - local_mean_obs_map(conds_B, e, 'itpc');
if itpc_circ
    [~, sig, ~] = ecg_bna_cluster_test_two_sample_circular(pt1.phasor, pt2.phasor, cfg);
    significance.itpc = sig;
else
    significance.itpc = zeros(size(difference.observed.itpc.mean), 'like', sig);
end

difference.observed.pha.mean = local_mean_obs_map(conds_A, e, 'pha') - local_mean_obs_map(conds_B, e, 'pha');
significance.pha = zeros(size(difference.observed.pha.mean), 'like', sig);

%% Bandpass (Hilbert)
[~, ~, ~, ~, pt1bp] = ecg_bna_triggered_time_loop_analytic(z_band, epoch1, w, bin_ts, n_time, n_stream, K1, true, itpc_circ);
[~, ~, ~, ~, pt2bp] = ecg_bna_triggered_time_loop_analytic(z_band, epoch2, w, bin_ts, n_time, n_stream, K2, true, itpc_circ);

[mean_diff, sig, ~] = ecg_bna_cluster_test_two_sample(pt1bp.pow, pt2bp.pow, 'unpaired', cfg);
difference.observed.powbp.mean = squeeze(mean_diff);
significance.powbp = sig;

difference.observed.itpcbp.mean = local_mean_obs_map(conds_A, e, 'itpcbp') - local_mean_obs_map(conds_B, e, 'itpcbp');
if itpc_circ
    [~, sig, ~] = ecg_bna_cluster_test_two_sample_circular(pt1bp.phasor, pt2bp.phasor, cfg);
    significance.itpcbp = sig;
else
    significance.itpcbp = zeros(size(difference.observed.itpcbp.mean), 'like', sig);
end

difference = local_finish_difference(difference, significance, cluster_z_values,conds_A(1).event(e), conds_B(1).event(e), K1, K2);
end

function epoch_idx = local_pooled_epoch_index(site_triggers, idxGroup, e)
obs = [];
for c = idxGroup(:).'
    obs = [obs, site_triggers.condition(c).event(e).observed(:).']; %#ok<AGROW>
end

obs = obs(:).';
epoch_idx.obs_idx = obs;
epoch_idx.K = numel(obs);
epoch_idx.K_sur = 0;
epoch_idx.P = 0;
end

function m = local_mean_obs_map(cond_slice, e, fld)
stack = zeros([size(cond_slice(1).event(e).observed.(fld).mean), numel(cond_slice)]);
for k = 1:numel(cond_slice)
    stack(:, :, k) = cond_slice(k).event(e).observed.(fld).mean;
end
m = mean(stack, 3);
end

function difference = local_finish_difference(difference, significance, cluster_z_values, event_a, event_b, K1, K2)

difference.time = event_a.time;
difference.tfr_time = event_a.tfr_time;
difference.observed.ntriggers = K1 + K2;
difference.observed.n_group_a = K1;
difference.observed.n_group_b = K2;
difference.significance = significance;
difference.cluster_z_values = cluster_z_values;

[difference.observed, difference.significance] = ...
    local_finalize_event_dims(difference.observed, difference.significance);
end

function [w, n_time] = local_event_window(ev_trig, width_native, bin_ts, n_time_default, native_sr)
if isfield(ev_trig, 'width_native') && ~isempty(ev_trig.width_native)
    width_use = ev_trig.width_native;
else
    width_use = width_native;
end
n_native = diff(width_use) + 1 - mod(diff(width_use) + 1, bin_ts);
w = width_use(1) + (0:n_native - 1);
n_time = n_native / bin_ts;
if n_time < 1 || ~isfinite(n_time)
    n_time = n_time_default;
end
native_sr = native_sr; %#ok<NASGU> reserved for future width checks
end

function [observed, sig] = local_finalize_event_dims(observed, sig)
trace_fields = {'evoked', 'pow', 'itpc', 'pha', 'powbp', 'itpcbp'};
stat_fields = {'mean', 'std', 'sterr'};

for fi = 1:numel(trace_fields)
    fn = trace_fields{fi};
    if ~isfield(observed, fn) || ~isstruct(observed.(fn))
        continue;
    end
    for si = 1:numel(stat_fields)
        sf = stat_fields{si};
        if ~isfield(observed.(fn), sf)
            continue;
        end
        x = observed.(fn).(sf);
        if isnumeric(x) && ndims(x) >= 3 && size(x, 1) == 1
            observed.(fn).(sf) = reshape(x, size(x, 2), size(x, 3));
        end
    end
end

if isstruct(sig)
    fns = fieldnames(sig);
    for i = 1:numel(fns)
        x = sig.(fns{i});
        if isnumeric(x) && ndims(x) >= 3 && size(x, 1) == 1
            sig.(fns{i}) = reshape(x, size(x, 2), size(x, 3));
        end
    end
end
end