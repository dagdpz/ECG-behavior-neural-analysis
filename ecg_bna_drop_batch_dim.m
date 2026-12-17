function x = ecg_bna_drop_batch_dim(x)
%ECG_BNA_DROP_BATCH_DIM  Remove leading singleton batch dim [1 x F x T] -> [F x T].
%
% Leaves [1 x T] evoked traces and [2 x F x T] conf95 unchanged.

if isempty(x) || ~isnumeric(x)
    return;
end

if ndims(x) >= 3 && size(x, 1) == 1
    x = reshape(x, size(x, 2), size(x, 3));
end

end