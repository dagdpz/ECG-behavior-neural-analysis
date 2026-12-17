function ecg_bna_apply_phase_colormap(ax, varargin)
%ECG_BNA_APPLY_PHASE_COLORMAP  Phase TFR colormap fixed to [-pi, pi].

if nargin > 1 && ~isempty(varargin{1})
    colormap(ax, varargin{1});
else
    colormap(ax, local_cyclic_phase_colormap());
end
set(ax, 'CLim', [-pi, pi]);
end

function cm = local_cyclic_phase_colormap(n)
if nargin < 1
    n = 256;
end

u = linspace(-1, 1, n)';
red = [1.00, 0.00, 0.00];
green = [0.00, 0.75, 0.00];
yellow = [1.00, 1.00, 0.00];
blue = [0.00, 0.00, 1.00];
cm = zeros(n, 3);

neg = u <= 0;
t = (u(neg) + 1);
half = t <= 0.5;
s = t(half) * 2;
idx_neg = find(neg);
cm(idx_neg(half), :) = bsxfun(@times, red, (1 - s)) + bsxfun(@times, yellow, s);
cm(idx_neg(~half), :) = bsxfun(@times, yellow, (1 - s)) + bsxfun(@times, green, s);

pos = u > 0;
t = u(pos);
half = t <= 0.5;
s = t(half) * 2;
idx_pos = find(pos);
cm(idx_pos(half), :) = bsxfun(@times, green, (1 - s)) + bsxfun(@times, blue, s);
s = (t(~half) - 0.5) * 2;
cm(idx_pos(~half), :) = bsxfun(@times, blue, (1 - s)) + bsxfun(@times, red, s);

cm(1, :) = red;
cm(end, :) = red;
end