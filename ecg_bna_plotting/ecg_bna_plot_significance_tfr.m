function ecg_bna_plot_significance_tfr(ax, sig_map)
%ECG_BNA_PLOT_SIGNIFICANCE_TFR  Cluster outline overlay (+1 red, -1 blue) on TFR axes.
if isempty(sig_map)
    return;
end
axes(ax); %#ok<LAXES>
hold(ax, 'on');
significance = double(squeeze(sig_map));
ecg_bna_draw_outlines(significance == 1, 'r');
ecg_bna_draw_outlines(significance == -1, 'b');
end