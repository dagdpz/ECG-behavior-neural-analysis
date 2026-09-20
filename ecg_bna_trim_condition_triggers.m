function [obs_triggers, sur_triggers] = ecg_bna_trim_condition_triggers( ...
    triggers, event_name, con_start_samples, con_end_samples, width_in_samples, n_stream)
%TRIM_CONDITION_TRIGGERS  Mask triggers to condition trials, stream, and event window.

obs_triggers = triggers.([event_name '_observed']);
sur_triggers = triggers.([event_name '_surrogate']);

obs_triggers = ecg_bna_mask_triggers_to_condition(obs_triggers, ...
    con_start_samples, con_end_samples, width_in_samples);
sur_triggers = ecg_bna_mask_triggers_to_condition(sur_triggers, ...
    con_start_samples, con_end_samples, width_in_samples);

obs_triggers = ecg_bna_mask_triggers_to_stream(obs_triggers, width_in_samples, n_stream);
sur_triggers = ecg_bna_mask_triggers_to_stream(sur_triggers, width_in_samples, n_stream);

sur_triggers = ecg_bna_subsample_trigger_matrix(sur_triggers);
if size(obs_triggers, 1) > 1
    obs_triggers = ecg_bna_subsample_trigger_matrix(obs_triggers);
else
    obs_triggers(obs_triggers == 0) = [];
    obs_triggers = obs_triggers(:).';
end

end


function trig = ecg_bna_mask_triggers_to_condition(trig, con_start_samples, ...
    con_end_samples, width_in_samples)

if isempty(trig)
    return;
end

if isrow(trig)
    trig = trig(:).';
    was_row = true;
else
    was_row = false;
end

trig(trig < con_start_samples(1) + width_in_samples(1)) = 0;
trig(trig > con_end_samples(end) + width_in_samples(2) - 2) = 0;

inbetween = isnan(trig);
for t = 1:numel(con_end_samples) - 1
    inbetween = inbetween | (trig < con_start_samples(t + 1) & trig > con_end_samples(t));
end
trig(inbetween) = 0;

if was_row
    trig = trig(:).';
end

end


function trig = ecg_bna_mask_triggers_to_stream(trig, width_in_samples, n_stream)
% Zero triggers whose aligned epoch window extends outside the site stream.

if isempty(trig) || n_stream <= 0
    return;
end

w_lo = width_in_samples(1);
w_hi = width_in_samples(2);
in_stream = trig > 0 & (trig + w_lo) >= 1 & (trig + w_hi) <= n_stream;
trig(trig > 0 & ~in_stream) = 0;

end
