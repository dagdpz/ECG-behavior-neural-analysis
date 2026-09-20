function y = ecg_bna_bin_rows(x, bin_ts)
%BIN_ROWS  Bin each row of [n_rows x n_time] with ecg_bna_bin_native_trace.

if isempty(x)
    y = x;
    return;
end

if isvector(x)
    x = x(:)';
end

if bin_ts <= 1
    y = single(x);
    return;
end

[n_rows, n_t] = size(x);
n_use = n_t - mod(n_t, bin_ts);
if n_use < bin_ts
    y = nan(n_rows, 0, 'like', x);
    return;
end

x_use = x(:, 1:n_use);
y = squeeze(mean(reshape(x_use.', bin_ts, n_use / bin_ts, n_rows), 1)).';
y = single(y);

end
