function S = ecg_bna_prepare_site_stream_triggers(Triggers, behavior, site, samples_per_block, fs, cfg)
%ECG_BNA_PREPARE_SITE_STREAM_TRIGGERS  Site/modality trigger prep for triggered analysis.
%
%   One function for what used to be:
%     map times → concat samples  +  condition/trial trim (hemisphere-aware)
%
%   Inputs
%     Triggers          - .<event>.ts, .blocks, .surrogate_ts [, .surrogate_blocks]
%     behavior          - session block_payload array
%     site              - site_info row (.Blocks, hemisphere/target)
%     samples_per_block - 1 x max(block), indexed by block number
%     fs                - modality Hz
%     cfg               - .WINDOWS, .CONDITIONS, .lfp.timestep, contra_ipsi_relative_to
%
%   Output S for ecg_bna_compute_triggered_variables:
%     .condition(cn).event(e).observed/surrogate/width_native/...
%     .trials, .trial_start_samples, .trial_end_samples, .n_stream

blocks = site.Blocks(:)';
n = samples_per_block(blocks);
off = zeros(1, max(blocks));
off(blocks) = cumsum([1, n(1:end-1)]);
n_stream = sum(n);
bin_ts = max(1, round(cfg.lfp.timestep * fs));

% --- assign block, perturbation and trial start/end samples ---
ibeh=ismember([behavior.block],blocks);
n_trials_per_block=arrayfun(@(x) numel(x.trial),behavior(ibeh));
tr_block=arrayfun(@(x,y) repmat(x.block,1,y),behavior(ibeh),n_trials_per_block,'UniformOutput',false);
tr_block=[tr_block{:}];
tr=vertcat(behavior(ibeh).trial);
[~,idxp]=ismember(tr_block, blocks); 
tr_pert=num2cell(site.Perturbation(idxp));
[tr.perturbation]=tr_pert{:};
ts = [tr.timestamp];
trial_start = round(ts * fs) + off(tr_block);
trial_end = trial_start(2:end) - 1;
trial_end(cumsum(n_trials_per_block))=cumsum(n);

% -- hemisphere transformation ---
trials = hemisphere_transformation(tr, site, cfg);

S.trials = trials;
S.trial_start_samples = trial_start;
S.trial_end_samples = trial_end;
S.n_stream = n_stream;

% ---- per WINDOW × condition: resample then trim ----
S.condition = struct();
for e = 1:numel(cfg.WINDOWS)
    W = cfg.WINDOWS(e);
    event_name = W.name;
    ev = Triggers.(event_name);
    
    b_ix=ismember(ev.blocks,blocks);

    obs_samples = round(ev.ts(b_ix) * fs) + off(ev.blocks(b_ix));
    sur_samples = round(ev.surrogate_ts(:,b_ix) * fs) + off(ev.blocks(b_ix));
    % gap-mask / invalid surrogates are marked as time==0; keep sample index 0
    % so equalize_trigger_matrix can drop them (do not map through off)
    sur_samples(ev.surrogate_ts(:, b_ix) == 0) = 0;

    % Align epoch so t = 0 (trigger) lies on a bin edge; extend window if needed.
    width_raw = [floor(W.t_start_s * fs), ceil(W.t_end_s * fs)];
    w_lo = floor(width_raw(1) / bin_ts) * bin_ts;
    n_native = ceil((width_raw(2) - w_lo + 1) / bin_ts) * bin_ts;
    width_native = [w_lo, w_lo + n_native - 1];

    for cn = 1:numel(cfg.CONDITIONS)
        S.condition(cn).label = cfg.CONDITIONS(cn).name;

        % --- find condition trials ---
        cond_trials = true(1, length(trials));
        params = cfg.CONDITIONS(cn).parameters;
        FN = fieldnames(params);

        for f = 1:numel(FN)
            fn = FN{f};
            cond_trials = cond_trials & ismember([trials.(fn)], params.(fn)(:)');
        end

        % --- 
        
        trigidx=any((obs_samples + width_native(1))>trial_start(cond_trials)' & (obs_samples + width_native(2))<trial_end(cond_trials)');


        if sum(trigidx) == 0
            S.condition(cn).event(e).valid = false;
            continue
        end

        obs_triggers = equalize_trigger_matrix(obs_samples(trigidx));
        sur_triggers = equalize_trigger_matrix(sur_samples(:,trigidx));

        S.condition(cn).event(e).valid = true;
        S.condition(cn).event(e).event_name = event_name;
        S.condition(cn).event(e).trials = find(cond_trials);
        S.condition(cn).event(e).ntrials = sum(cond_trials);
        S.condition(cn).event(e).observed = obs_triggers;
        S.condition(cn).event(e).surrogate = sur_triggers;
        S.condition(cn).event(e).width_native = width_native;
    end
end
end

function trial = hemisphere_transformation(trial, site, cfg)
if isempty(trial)
    return
end

rec_hemi_sign=NaN;
if isfield(cfg, 'contra_ipsi_relative_to') && isfield(site, cfg.contra_ipsi_relative_to)
    target = lower(site.(cfg.contra_ipsi_relative_to)(1)); %% = Hemisphere
    if target == 'l'; rec_hemi_sign = 1; elseif target == 'r';  rec_hemi_sign = -1; end
end

if isnan(rec_hemi_sign)
    error('epp_enrich_trials_for_unit:InvalidHemisphere', ...
        'Unit %s has missing or invalid hemisphere. Expected left (L/l) or right (R/r).', site.Site_ID);
end

target_pos_fields = {'tar_pos', 'nct_pos', 'fix_pos', 'reach_tar_pos_closest', 'saccade_tar_pos_closest', 'hemifield'};
hand_fields = {'demanded_hand', 'used_hand', 'reach_hand'};

for f = target_pos_fields
    if ~isfield(trial, f{1}), continue; end
    IN = [trial.(f{:})];
    if isreal(IN)
        OUT = num2cell(real(IN) * rec_hemi_sign);
    else
        OUT = num2cell(real(IN) * rec_hemi_sign + 1i * imag(IN));
    end
    [trial.(f{:})] = deal(OUT{:});
end
for f = hand_fields
    if ~isfield(trial, f{1}), continue; end
    IN = [trial.(f{:})];
    OUT = IN;
    OUT(IN == 1) = -1; % left hand
    OUT(IN == 2) = 1;  % right hand
    OUT = num2cell(OUT * rec_hemi_sign);
    [trial.(f{:})] = deal(OUT{:});
end

end

function triggers = equalize_trigger_matrix(trig)
%SUBSAMPLE_TRIGGER_MATRIX  Equalize valid trigger count across rows (minvalid).

if isempty(trig) 
    return;
end


n_iterations = size(trig, 1);
NNN = trig == 0;
AAA = all(NNN, 1);
TT = trig(:, ~AAA);
NNN = TT == 0;
valids = sum(~NNN, 2);

minvalid = min(valids);
if isempty(minvalid) || minvalid == 0
    triggers = zeros(n_iterations, 0);
    return;
end

nrows = size(NNN, 2);
todrawfrom = 1:nrows;
toremove = zeros(n_iterations, nrows - minvalid);

for sh = 1:n_iterations
    F = find(NNN(sh, :));
    todraw = todrawfrom;
    todraw(F) = [];
    randindex = rand(numel(todraw), 1);
    [~, randindex] = sort(randindex);
    ndrawn = nrows - numel(F) - minvalid;
    toremove(sh, :) = [F, todraw(randindex(1:max(ndrawn, 0)))] + (sh - 1) * nrows;
end

trigs = TT';
trigs(toremove) = [];
trigs = reshape(trigs, [minvalid, n_iterations]);
triggers = trigs';


end
