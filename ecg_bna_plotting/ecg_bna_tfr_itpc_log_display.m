function y = ecg_bna_tfr_itpc_log_display(x)
%ECG_BNA_TFR_ITPC_LOG_DISPLAY  Fig5 ITPC display scaling (Summary_Figures).
%   |x| <= 1 unchanged; |x| > 1 -> sign(x) * (log2(|x|) + 1)

y = x;
pos = x > 1;
neg = x < -1;
y(pos) = log2(x(pos)) + 1;
y(neg) = -(log2(abs(x(neg))) + 1);
end