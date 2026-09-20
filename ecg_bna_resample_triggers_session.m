function session_triggers = ecg_bna_resample_triggers_session(Triggers, blockstart, sr)
%RESAMPLE_TRIGGERS_SESSION  Map trigger times to block-local sample indices.
%
% Session-level: indices are relative to the start of each block (seconds →
% samples via blockstart). Site-specific concatenation is applied later by
% ecg_bna_map_session_triggers_to_site.

events = fieldnames(Triggers)';

for i = 1:numel(events)
    event_name = events{i};
    ev = Triggers.(event_name);

    obs_blocks = ev.blocks(:)';
    obs_samples = zeros(size(obs_blocks));
    for k = 1:numel(obs_blocks)
        b = obs_blocks(k);
        obs_samples(k) = ecg_bna_time_to_block_sample(ev.ts(k), b, blockstart, sr);
    end

    sur_blocks = ev.surrogate_blocks(:)';
    n_perm = size(ev.surrogate_ts, 1);
    n_trig = size(ev.surrogate_ts, 2);
    sur_samples = zeros(n_perm, n_trig, 'like', ev.surrogate_ts);
    for k = 1:n_trig
        b = sur_blocks(k);
        rel_t = ev.surrogate_ts(:, k) - blockstart(b);
        sur_samples(:, k) = round(rel_t * sr);
    end

    session_triggers.(event_name).observed.blocks = obs_blocks;
    session_triggers.(event_name).observed.samples = obs_samples;
    session_triggers.(event_name).surrogate.blocks = sur_blocks;
    session_triggers.(event_name).surrogate.samples = sur_samples;
end

end


function s = ecg_bna_time_to_block_sample(t, block_id, blockstart, sr)
s = round((t - blockstart(block_id)) * sr);
end
