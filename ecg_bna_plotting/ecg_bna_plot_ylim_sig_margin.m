function ylm = ecg_bna_plot_ylim_sig_margin(ylm, n_sig_stripes)
%ECG_BNA_PLOT_YLIM_SIG_MARGIN  Lower headroom for evoked sig stripes.
if nargin < 2 || isempty(n_sig_stripes)
    n_sig_stripes = 2;
end
dy = diff(ylm);
slot = dy / 40;
ylm(1) = ylm(1) - n_sig_stripes * slot - slot / 2;
end