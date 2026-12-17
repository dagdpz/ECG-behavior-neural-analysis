function [pow_stack, itpc_stack, n_sites] = ecg_bna_population_stack_condition_event( ...
    site_list, c_idx, e_idx, map_field)
%ECG_BNA_POPULATION_STACK_CONDITION_EVENT  [nSites x F x T] from triggered_site_data list.
%
%   Skips sites without conditions_valid(c_idx, e_idx) or NaN placeholders.

pow_arr = struct('mean', {});
itpc_arr = struct('mean', {});
n_sites = 0;

for s = 1:numel(site_list)
    site = site_list(s);
    if ~isfield(site, 'conditions_valid') ...
            || size(site.conditions_valid, 1) < c_idx ...
            || size(site.conditions_valid, 2) < e_idx ...
            || ~site.conditions_valid(c_idx, e_idx)
        continue;
    end
    ev = site.condition(c_idx).event(e_idx);
    if ~isfield(ev, map_field) || ~isstruct(ev.(map_field))
        continue;
    end
    blk = ev.(map_field);
    if ~isfield(blk, 'pow') || ~isfield(blk.pow, 'mean') ...
            || ~isfield(blk, 'itpc') || ~isfield(blk.itpc, 'mean')
        continue;
    end
    pm = blk.pow.mean;
    im = blk.itpc.mean;
    if isempty(pm) || all(isnan(pm(:)))
        continue;
    end
    n_sites = n_sites + 1;
    pow_arr(n_sites).mean = pm; %#ok<AGROW>
    itpc_arr(n_sites).mean = im; %#ok<AGROW>
end

if n_sites == 0
    pow_stack = [];
    itpc_stack = [];
else
    pow_stack = ecg_bna_stack_site_maps(pow_arr);
    itpc_stack = ecg_bna_stack_site_maps(itpc_arr);
end
end