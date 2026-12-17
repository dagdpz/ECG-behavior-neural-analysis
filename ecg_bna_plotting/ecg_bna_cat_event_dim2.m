function out = ecg_bna_cat_event_dim2(existing, chunk, sep)
%CAT_EVENT_DIM2  Concatenate event panels along time (dimension 2).

if isempty(chunk)
    out = existing;
    return;
end

if any(size(chunk)==1)
  chunk=chunk(:)';  
end


chunk = ecg_bna_drop_batch_dim(chunk);
if isa(chunk,'logical')
pad = false(size(chunk, 1), sep);
else
pad = nan(size(chunk, 1), sep, 'like', chunk);
end

if isempty(existing)
    out = cat(2, chunk, pad);
else
    out = cat(2, existing, chunk, pad);
end

end
