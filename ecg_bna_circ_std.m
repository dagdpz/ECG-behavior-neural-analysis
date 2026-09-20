function s = ecg_bna_circ_std(angles, dim)
%CIRC_STD  Circular standard deviation (radians) from angles in radians.

r = abs(mean(exp(1i * angles), dim));
s = sqrt(-2 * log(max(r, eps(class(r)))));

end
