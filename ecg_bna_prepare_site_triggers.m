function S = ecg_bna_prepare_site_triggers(site, session_triggers, trials, cfg)
%PREPARE_SITE_TRIGGERS  Map session triggers to site timeline, trim per condition.
%
% session_triggers: block-local indices from ecg_bna_resample_triggers_session
% Site mapping drops absent blocks; condition trim masks trial windows.

datatype = lower(cfg.to_trigger);
samples_fn = [cfg.to_trigger '_samples'];
native_sr = site.(datatype).native_sr;
bin_ts = site.(datatype).bin_ts;
n_stream = numel(site.(datatype).raw);

site_blocks = unique(site.block);
n_samples_per_block = ecg_bna_session_samples_per_block( ...
    site.block, site.(samples_fn), site_blocks);

S = struct();
S.resampled = ecg_bna_map_session_triggers_to_site( ...
    session_triggers, site, samples_fn);
S.site_blocks = site_blocks;
S.n_samples_per_block = n_samples_per_block;

trial_end_samples = 0;
for b = site_blocks(:)'
    blocktrials = site.block == b;
    prev_block_end = trial_end_samples(end);
    trial_end_samples = [trial_end_samples, prev_block_end + cumsum(site.(samples_fn)(blocktrials))]; %#ok<AGROW>
    trial_end_samples(end) = prev_block_end + sum(site.(samples_fn)(blocktrials));
end
trial_end_samples(1) = [];
S.trial_start_samples = [0, trial_end_samples(1:end - 1)] + 1;
S.trial_end_samples = trial_end_samples;

sitetrials = ph_get_unit_trials(site, trials);
positions = [sitetrials.tar_pos] - [sitetrials.fix_pos];
hemifields = num2cell(sign(real(positions)));
fixations = num2cell([sitetrials.fix_pos]);
positions = num2cell(positions);
[sitetrials.position] = deal(positions{:});
[sitetrials.hemifield] = deal(hemifields{:});
[sitetrials.fixation] = deal(fixations{:});
S.sitetrials = ph_LR_to_CI(cfg, site, sitetrials);

S.condition = struct();
for e = 1:size(cfg.analyse_states, 1)
    event_name = cfg.analyse_states{e, 1};
    state = cfg.analyse_states(e, :);
    width_raw = [floor(state{4} * native_sr), ceil(state{5} * native_sr)];
    [width_native, ~, ~] = ecg_bna_align_epoch_window(width_raw, bin_ts);

    for cn = 1:length(cfg.condition)
        S.condition(cn).label = cfg.condition(cn).name;

        cond_trials = ecg_bna_get_condition_trials(S.sitetrials, cfg.condition(cn));
        if sum(cond_trials) == 0
            S.condition(cn).event(e).valid = false;
            continue;
        end

        con_end_samples = S.trial_end_samples(cond_trials);
        con_start_samples = S.trial_start_samples(cond_trials);

        [obs_trig, sur_trig] = ecg_bna_trim_condition_triggers( ...
            S.resampled, event_name, con_start_samples, con_end_samples, ...
            width_native, n_stream);

        if isempty(obs_trig)
            S.condition(cn).event(e).valid = false;
            continue;
        end

        S.condition(cn).event(e).valid = true;
        S.condition(cn).event(e).event_name = event_name;
        S.condition(cn).event(e).trials = find(cond_trials);
        S.condition(cn).event(e).ntrials = sum(cond_trials);
        S.condition(cn).event(e).observed = obs_trig;
        S.condition(cn).event(e).surrogate = sur_trig;
        S.condition(cn).event(e).width_native = width_native;
    end
end

end
