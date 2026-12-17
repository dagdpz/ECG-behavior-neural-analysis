function ecg_bna_plot_significance_evoked(ax, sig_vec)
%ECG_BNA_PLOT_SIGNIFICANCE_EVOKED  Red/blue sig ticks below evoked trace (1 x time).
if isempty(sig_vec)
    return;
end
axes(ax); %#ok<LAXES>
hold(ax, 'on');
ylm = ylim(ax);
dy = diff(ylm);
slot = dy / 40;
y_neg = ylm(1) + slot;
y_pos = ylm(1) + 2 * slot;
significance = double(sig_vec(:).');
n = numel(significance);
y_neg_line = nan(1, n);
y_pos_line = nan(1, n);
y_neg_line(significance == -1) = y_neg;
y_pos_line(significance == 1) = y_pos;
plot(ax, 1:n, y_neg_line, 'b', 'linewidth', 3, 'HandleVisibility', 'off');
plot(ax, 1:n, y_pos_line, 'r', 'linewidth', 3, 'HandleVisibility', 'off');
end