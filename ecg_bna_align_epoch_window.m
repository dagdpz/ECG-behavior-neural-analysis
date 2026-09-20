function [width_out, w_offsets, n_binned] = ecg_bna_align_epoch_window(width_native, bin_ts)
%ALIGN_EPOCH_WINDOW  Trim epoch span to an integer multiple of bin_ts samples.
%
% width_native: [w_lo w_hi] sample offsets relative to trigger
% w_offsets:    w_lo:w_hi (native indices, length divisible by bin_ts)
% n_binned:     numel(w_offsets) / bin_ts

w_lo = width_native(1);
w_hi = width_native(2);
n_span = w_hi - w_lo + 1;
n_use = n_span - mod(n_span, bin_ts);
w_hi = w_lo + n_use - 1;
width_out = [w_lo, w_hi];
w_offsets = w_lo:w_hi;
n_binned = n_use / bin_ts;

end
