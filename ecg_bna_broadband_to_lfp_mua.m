function [LFP, MUA] = ecg_bna_broadband_to_lfp_mua(broadband, SR, cfg)
%ECG_BNA_BROADBAND_TO_LFP_MUA  Derive LFP and MUA from one broadband trace.
%
%   Ports the BB→LFP / BB→MUA path from Phys_preprocessing/TDT_trial_struct.m
%   (filter_function + mua_estimate / Stark & Abeles 2007).
%
%   Requires cfg.lfp.bb: notch_filter1/2, HP_filter, LP_median_filter, mua_lp_cutoff.
%   SR: .fs_bb, .sr_factor_LFP, .sr_factor_MUA (from main; session-level).
%
%   Outputs: LFP, MUA — 1 x n downsampled traces (single)

broadband = double(broadband(:)).';
bb = cfg.lfp.bb;
fs = SR.fs_bb;
sr_factor_lfp = SR.sr_factor_LFP;
sr_factor_mua = SR.sr_factor_MUA;

% LFP: notch → notch → HP → median LP → block-mean downsample
[b, a] = butter(2, bb.notch_filter1 * 2 / fs, 'stop');
y = filtfilt(b, a, broadband);

[b, a] = butter(2, bb.notch_filter2 * 2 / fs, 'stop');
y = filtfilt(b, a, y);

[b, a] = butter(4, bb.HP_filter * 2 / fs, 'high');
y = filtfilt(b, a, y);

n = floor(fs / bb.LP_median_filter);
n_med = ceil(n / 2);
n_end = n_med - 1;
data_temp = [repmat(mean(y(1:n_end)), 1, n_end), y, ...
    repmat(mean(y(end - n_end + 1:end)), 1, n_end)];
n_new = numel(data_temp) - n + 1;
y = zeros(1, n_new);
for s = 1:n_new
    tmp = sort(data_temp(s:s + n - 1));
    y(s) = tmp(n_med);
end

half = round(sr_factor_lfp / 2);
y = [y(1:half) y(1:end - half)];
n_keep = floor(numel(y) / sr_factor_lfp) * sr_factor_lfp;
y = y(1:n_keep);
LFP = single(mean(reshape(y, sr_factor_lfp, []), 1));

% optional post-LFP band filter (was prepare_site / eegfilt)
if isfield(cfg.lfp, 'filter') && cfg.lfp.filter{1}
    LFP = single(eegfilt(double(LFP), SR.fs_LFP, cfg.lfp.filter{2}, cfg.lfp.filter{3}));
end

% MUA: BP 300–6000 → clip ±2SD → square → LP → downsample → sqrt
bp_hi = min(6000, fs / 2 * 0.95);
[b, a] = butter(3, [300 bp_hi] / (fs / 2), 'bandpass');
y = filtfilt(b, a, broadband);

mu = mean(y);
sigma = std(y);
y = min(max(y, mu - 2 * sigma), mu + 2 * sigma);

y = y.^2;
y = lowpass(y, bb.mua_lp_cutoff, fs, 'ImpulseResponse', 'iir');

n_keep = floor(numel(y) / sr_factor_mua) * sr_factor_mua;
y = y(1:n_keep);
y = mean(reshape(y, sr_factor_mua, []), 1);
y(y < 0) = 0;
MUA = single(zscore(double(sqrt(y)))); % was prepare_site zscore
end

