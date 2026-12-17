function sites = ecg_bna_population_label_site_targets(sites, cfg)
%ECG_BNA_POPULATION_LABEL_SITE_TARGETS  Append hemisphere to target when split.
%
%   If cfg.combine_hemispheres, unchanged. Otherwise
%   site.target = [target '_' lower(hemisphere(1))] using hemisphere on each site.

if isempty(sites) || cfg.combine_hemispheres
    return;
end

for k = 1:numel(sites)
    if ~isfield(sites(k), 'target')
        continue;
    end
    h = local_hemisphere_letter(sites(k));
    if isempty(h)
        continue;
    end
    t = sites(k).target;
    if numel(t) >= 2 && t(end - 1) == '_' && lower(t(end)) == h
        continue;
    end
    sites(k).target = [t '_' h];
end
end

function h = local_hemisphere_letter(site)
h = '';
if isfield(site, 'hemisphere') && ~isempty(site.hemisphere)
    hem = site.hemisphere;
elseif isfield(site, 'Hemisphere') && ~isempty(site.Hemisphere)
    hem = site.Hemisphere;
else
    return;
end
h = lower(hem(1));
if h ~= 'l' && h ~= 'r'
    h = '';
end
end