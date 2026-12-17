function h = ecg_bna_plot_tfr_image_with_gaps(ax, cdata)
%ECG_BNA_PLOT_TFR_IMAGE_WITH_GAPS  image() with NaN gap columns transparent (axes black).
%
%   h = ecg_bna_plot_tfr_image_with_gaps(cdata)  uses gca
%   h = ecg_bna_plot_tfr_image_with_gaps(ax, cdata)

if nargin < 2
    cdata = ax;
    ax = gca;
end

axes(ax); %#ok<LAXES>
h = image(1:size(cdata, 2), 1:size(cdata, 1), cdata, 'CDataMapping', 'scaled');
set(ax, 'Color', [0 0 0]);
set(h, 'AlphaData', ~isnan(cdata));

end