function S = ecg_bna_prepare_condition_triggers(stream_triggers, behavior, site, samples_per_block, fs, cfg)
%ECG_BNA_PREPARE_CONDITION_TRIGGERS  Trim stream triggers to condition trial windows.
%
%   What remains from prepare_site_triggers after clock mapping moved out:
%     - trial start/end samples on the concatenated stream
%     - condition selection from behavior trials (hemisphere-aware)
%     - trim observed/surrogate triggers per WINDOW × condition
%
%   Site-specific: hemifield / hand CI flip depends on recording hemisphere.
%
%   Inputs
%     stream_triggers   - from ecg_bna_map_triggers_to_stream (one modality)
%                         .<event>.observed.samples / .surrogate.samples / .blocks
%     behavior          - block_payload array for this session
%     site              - site_info row (.Blocks, .Hemisphere, .Target/.target)
%     samples_per_block - 1 x max(block) counts (indexed by block number)
%     fs                - modality sampling rate (Hz)
%     cfg               - .WINDOWS, .CONDITIONS, .lfp.timestep, contra_ipsi_relative_to
%
%   Output S.condition(cn).event(e) with fields expected by
%   ecg_bna_compute_triggered_variables (observed/surrogate/width_native/...).

blocks = site.Blocks(:)';
n = samples_per_block(blocks);
off = zeros(1, max(blocks));
off(blocks) = [0, cumsum(n(1:end-1))];
n_stream = sum(n);

bin_ts = max(1, round(cfg.lfp.timestep * fs));

% ---- trials on concat timeline ----
[trials, trial_start, trial_end] = local_trials_on_stream(behavior, blocks, samples_per_block, off, fs);
trials = local_enrich_trials(trials, site, cfg);
S.trials = trials;
S.trial_start_samples = trial_start;
S.trial_end_samples = trial_end;
S.n_stream = n_stream;

% ---- condition × window trim ----
S.condition = struct();
for e = 1:numel(cfg.WINDOWS)
    W = cfg.WINDOWS(e);
    event_name = W.name;
    width_raw = [floor(W.t_start_s * fs), ceil(W.t_end_s * fs)];
    [width_native, ~, ~] = ecg_bna_align_epoch_window(width_raw, bin_ts);

    % adapt to trim_condition_triggers naming
    trig_pack = struct();
    trig_pack.([event_name '_observed']) = stream_triggers.(event_name).observed.samples;
    trig_pack.([event_name '_surrogate']) = stream_triggers.(event_name).surrogate.samples;

    for cn = 1:numel(cfg.CONDITIONS)
        S.condition(cn).label = cfg.CONDITIONS(cn).name;

        cond_trials = ecg_bna_get_condition_trials(trials, cfg.CONDITIONS(cn));
        if sum(cond_trials) == 0
            S.condition(cn).event(e).valid = false;
            continue
        end

        [obs_trig, sur_trig] = ecg_bna_trim_condition_triggers( ...
            trig_pack, event_name, ...
            trial_start(cond_trials), trial_end(cond_trials), ...
            width_native, n_stream);

        if isempty(obs_trig)
            S.condition(cn).event(e).valid = false;
            continue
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

function [trials, trial_start, trial_end] = local_trials_on_stream(behavior, blocks, samples_per_block, off, fs)
trials = [];
trial_start = [];
trial_end = [];
for ib = 1:numel(blocks)
    b = blocks(ib);
    ibeh = find([behavior.block] == b, 1);
    if isempty(ibeh) || isempty(behavior(ibeh).trial)
        continue
    end
    tr = behavior(ibeh).trial(:);
    for t = 1:numel(tr)
        tr(t).block = b;
    end
    ts = [tr.timestamp];
    starts = round(ts * fs) + off(b);
    ends = [starts(2:end) - 1, off(b) + samples_per_block(b)];

    trials = [trials; tr]; %#ok<AGROW>
    trial_start = [trial_start, starts]; %#ok<AGROW>
    trial_end = [trial_end, ends]; %#ok<AGROW>
end
end

function trials = local_enrich_trials(trials, site, cfg)
if isempty(trials)
    return
end

% perturbation: stamp from site.Perturbation(block), same as epp concatenate_blocks
site_blocks = [];
site_pert = [];
if isfield(site, 'Blocks')
    site_blocks = site.Blocks(:)';
end
if isfield(site, 'Perturbation') && ~isempty(site.Perturbation)
    site_pert = site.Perturbation(:)';
    if isscalar(site_pert) && ~isempty(site_blocks)
        site_pert = repmat(site_pert, numel(site_blocks), 1);
    end
end
for t = 1:numel(trials)
    pert = 0;
    if isfield(trials, 'block') && ~isempty(site_blocks) && ~isempty(site_pert)
        bi = find(site_blocks == trials(t).block, 1);
        if ~isempty(bi) && bi <= numel(site_pert)
            pert = site_pert(bi);
        end
    end
    trials(t).perturbation = pert;
end

% hemifield / position from MonkeyPsych fields when present
if isfield(trials, 'tar_pos') && isfield(trials, 'fix_pos')
    positions = [trials.tar_pos] - [trials.fix_pos];
    hemifields = num2cell(sign(real(positions)));
    fixations = num2cell([trials.fix_pos]);
    positions = num2cell(positions);
    [trials.position] = deal(positions{:});
    [trials.hemifield] = deal(hemifields{:});
    [trials.fixation] = deal(fixations{:});
end

% LR → CI (same rule as ph_LR_to_CI: flip for right hemisphere)
target = '';
if isfield(cfg, 'contra_ipsi_relative_to') && isfield(site, cfg.contra_ipsi_relative_to)
    target = site.(cfg.contra_ipsi_relative_to);
elseif isfield(site, 'target')
    target = site.target;
elseif isfield(site, 'Target')
    target = site.Target;
elseif isfield(site, 'Site_ID')
    target = site.Site_ID;
end
flip_right = false;
if ~isempty(target) && numel(target) >= 2
    flip_right = strcmpi(target(end-1:end), '_R') || strcmpi(target(end-1:end), '_r');
elseif isfield(site, 'Hemisphere') && ~isempty(site.Hemisphere)
    flip_right = lower(site.Hemisphere(1)) == 'r';
end
% Space: flip LR → CI for right-hemisphere sites
if flip_right && isfield(trials, 'hemifield')
    poptr = num2cell([trials.hemifield] * -1);
    [trials.hemifield] = deal(poptr{:});
    if isfield(trials, 'position')
        poptr = cellfun(@(x) x .* [-1, 1], {trials.position}, 'UniformOutput', false);
        [trials.position] = deal(poptr{:});
    end
    if isfield(trials, 'fixation')
        poptr = cellfun(@(x) x .* [-1, 1], {trials.fixation}, 'UniformOutput', false);
        [trials.fixation] = deal(poptr{:});
    end
end

% Hand: match epp hemisphere_transformation
%   monkeypsych 1/2 → signed L/R (-1/1), then × hemi sign (L=+1, R=-1) → CI
rec_hemi_sign = 1 - 2 * flip_right; % false→+1, true→-1
hand_fields = {'reach_hand', 'demanded_hand', 'used_hand'};
for hf = 1:numel(hand_fields)
    fn = hand_fields{hf};
    if ~isfield(trials, fn)
        continue
    end
    IN = [trials.(fn)];
    OUT = IN;
    OUT(IN == 1) = -1; % left
    OUT(IN == 2) = 1;  % right
    OUT = num2cell(OUT * rec_hemi_sign);
    [trials.(fn)] = deal(OUT{:});
end
end
