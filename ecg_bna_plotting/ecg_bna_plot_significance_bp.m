function ecg_bna_plot_significance_bp(ax, sig_map, n_bands, stp)
%ECG_BNA_PLOT_SIGNIFICANCE_BP  Per-band sig ticks (band color; ± on same row).
if isempty(sig_map) || nargin < 4 || isempty(stp)
    return;
end
axes(ax); %#ok<LAXES>
hold(ax, 'on');
sig_map = squeeze(sig_map);
if isvector(sig_map)
    sig_map = reshape(sig_map, 1, []);
end
n_time = size(sig_map, 2);
ylm = ylim(ax);
significance = double(sig_map);
if nargin < 3 || isempty(n_bands)
    n_bands = size(significance, 1);
end
band_colors = cool(n_bands);
y_row = ylm(1) + ((1:n_bands) - 0.5)' * stp;
for b = 1:n_bands
    sig_b = significance(b, :);
    is_sig = sig_b == 1 | sig_b == -1;
    y_sig = nan(1, n_time);
    y_sig(is_sig) = y_row(b);
    plot(ax, 1:n_time, y_sig, 'Color', band_colors(b, :), ...
        'linewidth', 3, 'HandleVisibility', 'off');
end
end