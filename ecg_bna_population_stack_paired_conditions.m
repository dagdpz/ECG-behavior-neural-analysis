function [pow1, pow2, itpc1, itpc2, n_sites] = ecg_bna_population_stack_paired_conditions( ...
    site_list, idxA, idxB, e_idx, map_field)
%ECG_BNA_POPULATION_STACK_PAIRED_CONDITIONS  Paired sites; mean map per condition group.

idxA = idxA(:).';
idxB = idxB(:).';
all_idx = [idxA, idxB];

pow1_arr = struct('mean', {});
pow2_arr = struct('mean', {});
itpc1_arr = struct('mean', {});
itpc2_arr = struct('mean', {});
n_sites = 0;

for s = 1:numel(site_list)
    site = site_list(s);
    if ~isfield(site, 'conditions_valid')
        continue;
    end
    cv = site.conditions_valid;
    if size(cv, 1) < max(all_idx) || size(cv, 2) < e_idx
        continue;
    end
    if ~all(cv(all_idx, e_idx))
        continue;
    end
    m_pow_a = local_mean_group_map(site, idxA, e_idx, map_field, 'pow');
    m_pow_b = local_mean_group_map(site, idxB, e_idx, map_field, 'pow');
    m_itpc_a = local_mean_group_map(site, idxA, e_idx, map_field, 'itpc');
    m_itpc_b = local_mean_group_map(site, idxB, e_idx, map_field, 'itpc');
    if isempty(m_pow_a) || all(isnan(m_pow_a(:))) || all(isnan(m_pow_b(:)))
        continue;
    end
    n_sites = n_sites + 1;
    pow1_arr(n_sites).mean = m_pow_a; %#ok<AGROW>
    pow2_arr(n_sites).mean = m_pow_b; %#ok<AGROW>
    itpc1_arr(n_sites).mean = m_itpc_a; %#ok<AGROW>
    itpc2_arr(n_sites).mean = m_itpc_b; %#ok<AGROW>
end

if n_sites < 2
    pow1 = [];
    pow2 = [];
    itpc1 = [];
    itpc2 = [];
    return;
end

pow1 = ecg_bna_stack_site_maps(pow1_arr);
pow2 = ecg_bna_stack_site_maps(pow2_arr);
itpc1 = ecg_bna_stack_site_maps(itpc1_arr);
itpc2 = ecg_bna_stack_site_maps(itpc2_arr);
end

function m = local_mean_group_map(site, idxGroup, e_idx, map_field, par)
stack = [];
for c = idxGroup(:).'
    b = site.condition(c).event(e_idx).(map_field);
    if ~isfield(b, par)
        m = [];
        return;
    end
    stack(:, :, end + 1) = b.(par).mean; %#ok<AGROW>
end
m = mean(stack, 3);
end