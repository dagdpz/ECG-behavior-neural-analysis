function [ylm, stp] = ecg_bna_plot_bp_ylim_sig_margin(ax, n_bands)
%ECG_BNA_PLOT_BP_YLIM_SIG_MARGIN  Reserve band rows under BP traces for sig ticks.
ylm = ylim(ax);
stp = diff(ylm) / 50;
ylm(1) = ylm(1) - n_bands * stp;
ylim(ax, ylm);
end