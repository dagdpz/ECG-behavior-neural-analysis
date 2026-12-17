function lim = ecg_bna_tfr_collim(cdata)
%ECG_BNA_TFR_COLLIM  Finite [min max] for one TFR panel (NaNs ignored).

x = cdata(isfinite(cdata));
if isempty(x)
    lim = [0, 1];
else
    lim = [min(x(:)), max(x(:))];
end
end