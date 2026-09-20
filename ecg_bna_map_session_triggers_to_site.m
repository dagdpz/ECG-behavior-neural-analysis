function resampled = ecg_bna_map_session_triggers_to_site(session_triggers, site, samples_fn)
%MAP_SESSION_TRIGGERS_TO_SITE  Block-local session triggers → site concat indices.
%
% Drops triggers from blocks absent in this site. Validates sample range
% against this site's per-block native sample counts.

site_blocks = unique(site.block);
n_samples_per_block = ecg_bna_session_samples_per_block( ...
    site.block, site.(samples_fn), site_blocks);

block_offset = zeros(1, max(site_blocks));
cum = 0;
for ib = 1:numel(site_blocks)
    b = site_blocks(ib);
    block_offset(b) = cum;
    cum = cum + n_samples_per_block(2, ib);
end

events = fieldnames(session_triggers)';
resampled = struct();

for i = 1:numel(events)
    event_name = events{i};
    ev = session_triggers.(event_name);

    resampled.([event_name '_observed']) = ecg_bna_map_observed_triggers( ...
        ev.observed, site_blocks, n_samples_per_block, block_offset);
    resampled.([event_name '_surrogate']) = ecg_bna_map_surrogate_triggers( ...
        ev.surrogate, site_blocks, n_samples_per_block, block_offset);
end

end


function global_idx = ecg_bna_map_observed_triggers(obs, site_blocks, n_samples_per_block, block_offset)
global_idx = zeros(size(obs.samples));
for k = 1:numel(obs.samples)
    global_idx(k) = ecg_bna_block_sample_to_global( ...
        obs.blocks(k), obs.samples(k), site_blocks, n_samples_per_block, block_offset);
end
end


function global_idx = ecg_bna_map_surrogate_triggers(sur, site_blocks, n_samples_per_block, block_offset)
global_idx = zeros(size(sur.samples));
for k = 1:size(sur.samples, 2)
    b = sur.blocks(k);
    ib = find(site_blocks == b, 1);
    if isempty(ib)
        continue;
    end
    max_s = n_samples_per_block(2, ib);
    off = block_offset(b);
    col = sur.samples(:, k);
    col(col <= 0 | col > max_s) = 0;
    col(col > 0) = col(col > 0) + off;
    col(col == off) = 0;
    global_idx(:, k) = col;
end
end


function g = ecg_bna_block_sample_to_global(block_id, sample_in_block, site_blocks, n_samples_per_block, block_offset)
g = 0;
if sample_in_block <= 0
    return;
end
ib = find(site_blocks == block_id, 1);
if isempty(ib)
    return;
end
max_s = n_samples_per_block(2, ib);
if sample_in_block > max_s
    return;
end
off = block_offset(block_id);
g = off + sample_in_block;
if g == off
    g = 0;
end
end
