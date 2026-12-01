function cond_trials = ecg_bna_get_condition_trials(trials, condition)
%ECG_BNA_GET_CONDITION_TRIALS  Logical mask of trials matching one condition.
%
%   Prefers epp-style: condition.parameters.<field>
%   Falls back to flat legacy fields (skips name/color/type/...).

n = length(trials);
cond_trials = true(1, n);
if n == 0
    return
end

if isfield(condition, 'parameters') && ~isempty(condition.parameters)
    params = condition.parameters;
    FN = fieldnames(params);
    require_all = true; % missing trial field → no match (epp)
else
    params = condition;
    FN = setdiff(fieldnames(condition), ...
        {'name', 'color', 'type', 'completed', 'accepted', 'Rpeak_field', 'parameters'}, ...
        'stable');
    require_all = false;
end

for f = 1:numel(FN)
    fn = FN{f};
    if ~isfield(trials, fn)
        if require_all
            cond_trials(:) = false;
            return
        end
        continue
    end
    cond_trials = cond_trials & ismember([trials.(fn)], params.(fn)(:)');
end
end
