function E = ecg_bna_epoch_slice_at_bin(signal, trig, w_bin, n_stream)
%ECG_BNA_EPOCH_SLICE_AT_BIN  K x bin_ts (vector signal) or C x K x bin_ts.

trig = trig(:);
K = numel(trig);
w_bin = w_bin(:).';
idx = bsxfun(@plus, trig, w_bin);

if size(signal, 1) == 1
    signal = signal(:).';
    E = reshape(signal(idx), K, numel(w_bin));
    return;
end

C = size(signal, 1);
E = reshape(signal(:, idx(:)), C, K, numel(w_bin));
end