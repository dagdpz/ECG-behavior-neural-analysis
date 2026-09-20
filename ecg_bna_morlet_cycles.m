function [n_c, s, morlet_borders] = ecg_bna_morlet_cycles(frequencies, n_cycles_max)
% Frequency-dependent Morlet width: fewer cycles at low f, up to n_cycles_max at high f.
%
% n_c(f) = max(1, min(n_cycles_max, f / cycles_scale))
%
% cycles_scale is hard-coded for now (move to cfg.lfp when tuning is stable).
% Same idea as FieldTrip/EEGLAB: width can vary per frequency of interest.

cycles_scale = 4;

n_c = max(1, min(n_cycles_max, frequencies / cycles_scale));
s = n_c ./ (2 * pi * frequencies);
morlet_borders = max(n_c ./ (2 * frequencies));

end
