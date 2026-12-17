function map_field = ecg_bna_population_map_field(cfg)
%ECG_BNA_POPULATION_MAP_FIELD  Which per-site event block to stack at population level.
%
%   'observed' | 'normalized' (default 'observed').

map_field = cfg.lfp.population_map_source;
if ischar(map_field)
    map_field = strtrim(map_field);
end
if ~ismember(map_field, {'observed', 'normalized'})
    error('ecg_bna_population_map_field:InvalidSource', ...
        'cfg.lfp.population_map_source must be ''observed'' or ''normalized''.');
end
end