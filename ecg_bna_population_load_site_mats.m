function site_list = ecg_bna_population_load_site_mats(cfg, monkey, targets)
%ECG_BNA_POPULATION_LOAD_SITE_MATS  Load triggered_site_data from Per_Site folder.
%
%   monkey - cfg.monkeys{m} or 'all' (no monkey prefix filter)
%   targets - cell of cfg.targets (lower matching applied to site.target)

data_path_LFP = cfg.fldr.LFP_sites;
if strcmpi(monkey, 'all')
    listing = dir(fullfile(data_path_LFP, '*.mat'));
else
    prefix = monkey(1:min(3, numel(monkey)));
    listing = dir(fullfile(data_path_LFP, ['*' prefix '*.mat']));
end

idx = 0;
targets_lower = lower(targets);

for f = 1:numel(listing)
    if listing(f).isdir
        continue;
    end
    loaded = load(fullfile(data_path_LFP, listing(f).name), 'triggered_site_data');
    site_LFP = loaded.triggered_site_data;
    if ~any(site_LFP.conditions_valid(:))
        continue;
    end
    t_site = lower(site_LFP.target);
    if ~any(cellfun(@(t) ~isempty(strfind(t_site, t)), targets_lower))
        continue;
    end
    idx = idx + 1;
    site_list(idx) = site_LFP; %#ok<AGROW>
end
site_list = ecg_bna_population_label_site_targets(site_list, cfg);
end