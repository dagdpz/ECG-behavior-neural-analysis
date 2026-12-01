function out = ecg_bna_map_triggers_to_stream(Triggers, samples_per_block,blocks,samplingrate)

%ecg_bna_map_triggers_to_stream(Triggers, stream)
%ECG_BNA_MAP_TRIGGERS_TO_STREAM  Block-local times → concat sample indices (one modality).
%
%   s = round(t * fs) + block_offset
%   Timestamps already relative to block onset (epp_get_events).
%   Call once per modality from main. Half-bin LFP shift deferred.
%
%   stream fields: .blocks, .n_samples, .sr_factor, .fs

off = zeros(1, max(blocks));
n = samples_per_block(blocks);
off(blocks) = [0, cumsum(n(1:end-1))];

events = fieldnames(Triggers)';
for i = 1:numel(events)
    ev = Triggers.(events{i});

    out.(events{i}).blocks  = ev.blocks(:);
    out.(events{i}).observed.samples = round(ev.ts * samplingrate) + off(ev.blocks);
    out.(events{i}).surrogate.samples = round(ev.surrogate_ts * samplingrate) + off(ev.blocks);

end
end
