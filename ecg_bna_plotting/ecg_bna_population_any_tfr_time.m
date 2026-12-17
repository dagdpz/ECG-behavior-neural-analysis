function tfr_time = ecg_bna_population_any_tfr_time(sites, e_idx)
%ECG_BNA_POPULATION_ANY_TFR_TIME  First non-empty time axis for event e_idx.
%
%   sites — triggered_site_data struct array (same SR / grid assumed).

tfr_time = [];
for s = 1:numel(sites)
    if ~isfield(sites(s), 'condition') || numel(sites(s).condition) < 1
        continue;
    end
    for c = 1:numel(sites(s).condition)
        ev = sites(s).condition(c).event(e_idx);
        if isfield(ev, 'tfr_time') && numel(ev.tfr_time) > 1
            tfr_time = ev.tfr_time(:)';
            return;
        end
        if isfield(ev, 'time') && numel(ev.time) > 1
            tfr_time = ev.time(:)';
            return;
        end
    end
end

if isempty(tfr_time)
    error('ecg_bna_population_any_tfr_time:NoTime', ...
        'No time vector for event %d; rerun per-site processing.', e_idx);
end

end