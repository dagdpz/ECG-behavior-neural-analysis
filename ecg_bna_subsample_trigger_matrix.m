function triggers = ecg_bna_subsample_trigger_matrix(triggers)
%SUBSAMPLE_TRIGGER_MATRIX  Equalize valid trigger count across rows (minvalid).

n_iterations = size(triggers, 1);
NNN = triggers == 0;
AAA = all(NNN, 1);
TT = triggers(:, ~AAA);
NNN = TT == 0;
nRpeaks = sum(~NNN, 2);

minvalid = min(nRpeaks);
if isempty(minvalid) || minvalid == 0
    triggers = zeros(n_iterations, 0);
    return;
end

nrows = size(NNN, 2);
todrawfrom = 1:nrows;
toremove = zeros(n_iterations, nrows - minvalid);

for sh = 1:n_iterations
    F = find(NNN(sh, :));
    todraw = todrawfrom;
    todraw(F) = [];
    randindex = rand(numel(todraw), 1);
    [~, randindex] = sort(randindex);
    ndrawn = nrows - numel(F) - minvalid;
    toremove(sh, :) = [F, todraw(randindex(1:max(ndrawn, 0)))] + (sh - 1) * nrows;
end

trigs = TT';
trigs(toremove) = [];
trigs = reshape(trigs, [minvalid, n_iterations]);
triggers = trigs';

end
