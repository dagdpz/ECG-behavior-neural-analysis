function n_samples_per_block = ecg_bna_session_samples_per_block(trial_blocks, trial_samples, blocks)
%SESSION_SAMPLES_PER_BLOCK  Cumulative native samples per block (session timeline).
%
% trial_blocks: [1 x n_trials] block ID per trial (site.block or trials.block)
% trial_samples: [1 x n_trials] samples per trial (e.g. site.LFP_samples)
% blocks: ordered block IDs for the session

trial_blocks = trial_blocks(:)';
trial_samples = trial_samples(:)';

n_samples_per_block = zeros(2, numel(blocks));
for b = 1:numel(blocks)
    B = blocks(b);
    n_samples_per_block(:, b) = [B; sum(trial_samples(trial_blocks == B))];
end

end
