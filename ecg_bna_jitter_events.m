function Triggers = ecg_bna_jitter_events(IN, cfg)
%ECG_BNA_JITTER_EVENTS  Surrogate event times (point-process, per-block).
%
%   Triggers = ecg_bna_jitter_events(IN, cfg)
%
%   IN from ecg_bna_get_events:
%     .ts, .blocks, .valid_ts
%     .interval_starts, .interval_ends  - offsets from each event (lo<=0<=hi)
%     .intervals                        - optional widths / RR lengths
%
%   cfg.jitter_method:
%     'uniform dithering'  - independent U[lo,hi] per event (trial/IBI box)
%     'train_jitter'       - one common shift per perm per block
%     'bin jitter'         - Amarasingham conditional interval jitter (fixed Δ bins)
%     'interval shuffling' - permute ISIs within block, reconstruct
%     'interval_jitter'    - add noise to ISIs (NOT Amarasingham; legacy name)
%     'isi dithering'      - permute ISIs + noise within block
%     'jisi dithering'     - shuffle before/after ISI proportions (per block)
%     'pseudo jisi dithering' - shuffle before & after ISIs independently
%
%   cfg.jitter_bin_s (for 'bin jitter'): bin width Δ in seconds.
%     Default: median(intervals)/2 when unset.
%
%   cfg.mask_invalid_gaps (default true):
%     After jitter, zero surrogates that land deep inside "invalid" gaps
%     between non-consecutive valid events (plus before first / after last
%     valid in each block). Grace = mean(intervals)/2.
%
%   Output (always aligned):
%     .ts, .blocks, .surrogate_ts (N x n_valid; 0 = masked),
%     .surrogate_blocks, .intervals, .surrogate_intervals
%
%   Never diffs timestamps across blocks.

N = cfg.n_permutations;
method = cfg.jitter_method;
do_gap_mask = true;
if isfield(cfg, 'mask_invalid_gaps')
    do_gap_mask = logical(cfg.mask_invalid_gaps);
end

ts_all = IN.ts(:)';
blocks_all = IN.blocks(:)';
n_all = numel(ts_all);
if n_all == 0
    Triggers.ts = [];
    Triggers.blocks = [];
    Triggers.surrogate_ts = zeros(N, 0);
    Triggers.surrogate_blocks = [];
    Triggers.intervals = [];
    Triggers.surrogate_intervals = zeros(N, 0);
    return
end

valid_idx = IN.valid_ts(:).';
if isempty(valid_idx)
    valid_idx = 1:n_all;
end
valid_idx = valid_idx(valid_idx >= 1 & valid_idx <= n_all);

lo_all = IN.interval_starts(:)';
hi_all = IN.interval_ends(:)';
if numel(lo_all) ~= n_all || numel(hi_all) ~= n_all
    error('ecg_bna_jitter_events:IntervalSize', ...
        'interval_starts/ends must match numel(ts) (%d).', n_all);
end

% intervals early (bin-width default + gap mask)
if isfield(IN, 'intervals') && ~isempty(IN.intervals) ...
        && numel(IN.intervals) == n_all
    intervals_all = IN.intervals(:)';
else
    intervals_all = (hi_all - lo_all);
end

% method family + flags (set once; used inside the block loop)
do_permute = false;
do_noise = false;
independent_sides = false;
bin_delta = NaN;
switch method
    case 'uniform dithering'
        % Spike-centered / box dither: each event ~ U[ts+lo, ts+hi].
        % Refs: Abeles & Gat (2001) Network; Hatsopoulos et al. (2003) J Neurophysiol;
        %   Louis et al. (2010) J Neurosci Methods; Stella et al. (2022) eNeuro
        %   (UD). Caveat: spike-centered jitter can inflate sync (Platkiewicz
        %   et al. 2017 Neural Comput; Amarasingham et al. 2012 J Neurophysiol).
        family = 'uniform';

    case 'train_jitter'
        % Whole-train shift (trial/train shifting): one Δ per permutation.
        % Refs: Pipa et al. (2008) J Comput Neurosci; Louis et al. (2010)
        %   J Neurosci Methods; Stella et al. (2022) eNeuro (TR-SHIFT).
        family = 'train';

    case 'bin jitter'
        % Conditional interval jitter: redraw uniform inside fixed Δ-bins
        %   t' = Δ*floor(t/Δ) + U[0,Δ). Null = placement | bin counts.
        % Refs: Date et al. (1998); Amarasingham et al. (2012) J Neurophysiol
        %   107:517-531; Amarasingham et al. arXiv:1111.4296 (supplement).
        family = 'bin';
        if isfield(cfg, 'jitter_bin_s') && ~isempty(cfg.jitter_bin_s) ...
                && isfinite(cfg.jitter_bin_s) && cfg.jitter_bin_s > 0
            bin_delta = cfg.jitter_bin_s;
        else
            bin_delta = median(intervals_all(intervals_all > 0)) / 2;
            if ~(isfinite(bin_delta) && bin_delta > 0)
                error('ecg_bna_jitter_events:BinWidth', ...
                    ['bin jitter needs cfg.jitter_bin_s > 0 or positive ', ...
                     'intervals to derive a default.']);
            end
        end

    case 'interval shuffling'
        % ISI permutation within block (preserve interval multiset / rate).
        % Refs: Theiler et al. (1992) Physica D (surrogate idea); common RR/ISI
        %   shuffle in cardiac & spike work, e.g. Louis et al. (2010)
        %   J Neurosci Methods; Rivolta et al. HRV surrogate reviews.
        family = 'isi';
        do_permute = true;

    case 'interval_jitter'
        % Legacy name: additive ISI noise + rebuild (NOT Amarasingham bins).
        % Softens interval lengths while keeping order; ad hoc scale here.
        % Loose kin of interval randomization; prefer 'bin jitter' or shuffle
        % for a named null. See also Pazienti et al. (2008) on dither scale.
        family = 'isi';
        do_noise = true;

    case 'isi dithering'
        % ISI permute + noise (stronger destruction than shuffle alone).
        % Combination of interval shuffling + interval_jitter; rarely needed
        % beyond plain shuffle (Stella et al. 2022 compare related surrogates).
        family = 'isi';
        do_permute = true;
        do_noise = true;

    case 'jisi dithering'
        % Joint-ISI: shuffle before/after proportions, keep local I1+I2 sum.
        % ECG-BNA / lab method for local cardiac-phase null (no external
        % peer-reviewed citation known; internal to this codebase lineage).
        family = 'jisi';

    case 'pseudo jisi dithering'
        % Like jisi but shuffle before- and after-ISIs independently.
        % Stronger / less faithful than jisi; ECG-BNA internal variant.
        family = 'jisi';
        independent_sides = true;

    otherwise
        error('ecg_bna_jitter_events:UnknownMethod', ...
            'Unknown cfg.jitter_method: %s', method);
end

% ---- per-block jitter ----
ts_jit = nan(N, n_all);
for b = unique(blocks_all)
    ix = find(blocks_all == b);
    ts_b = ts_all(ix);
    lo_b = lo_all(ix);
    hi_b = hi_all(ix);
    n = numel(ts_b);
    if n == 0
        continue
    end

    switch family
        case 'uniform'
            % independent U[ts+lo, ts+hi] per event
            ts_jit(:, ix) = ts_b + lo_b + (hi_b - lo_b) .* rand(N, n);

        case 'train'
            % one common shift per perm; fall back to uniform if boxes incompatible
            d_lo = max(lo_b);
            d_hi = min(hi_b);
            if ~(isfinite(d_lo) && isfinite(d_hi)) || d_lo > d_hi
                ts_jit(:, ix) = ts_b + lo_b + (hi_b - lo_b) .* rand(N, n);
            else
                d = d_lo + (d_hi - d_lo) * rand(N, 1);
                ts_jit(:, ix) = ts_b + d;
            end

        case 'bin'
            % conditional uniform redraw inside Δ-aligned bins
            bin0 = bin_delta * floor(ts_b / bin_delta);
            ts_jit(:, ix) = bin0 + bin_delta * rand(N, n);

        case 'isi'
            % permute and/or noise ISIs; reconstruct from first event
            if n == 1
                ts_jit(:, ix) = ts_b + lo_b + (hi_b - lo_b) .* rand(N, 1);
                continue
            end
            td = diff(ts_b);
            jitter_range = 2 * max(std(td), mean(hi_b - lo_b));
            for p = 1:N
                td_p = td;
                if do_permute
                    td_p = td_p(randperm(numel(td_p)));
                end
                if do_noise
                    td_p = td_p + (rand(size(td_p)) - 0.5) * jitter_range;
                    td_p = max(td_p, eps); % keep temporal order
                end
                ts_jit(p, ix) = cumsum([ts_b(1), td_p]);
            end

        case 'jisi'
            % joint-ISI (or pseudo) proportion shuffle within block
            if n < 2
                ts_jit(:, ix) = repmat(ts_b, N, 1);
                continue
            end
            td = diff(ts_b);
            I1 = [ts_b(1), td];
            I2 = [td, td(end) + td(1)];
            interval_sums = I1 + I2;
            proportions = I1 ./ interval_sums;
            real_distances = proportions .* interval_sums;
            if independent_sides
                [~, ix1] = sort(rand(N, n), 2);
                [~, ix2] = sort(rand(N, n), 2);
                sI1 = I1(ix1);
                sI2 = I2(ix2);
                displacement = (sI1 ./ (sI1 + sI2)) .* interval_sums - real_distances;
            else
                [~, IX] = sort(rand(N, n), 2);
                displacement = proportions(IX) .* interval_sums - real_distances;
            end
            ts_jit(:, ix) = ts_b + displacement;
    end
end

% ---- optional invalid-gap post-mask (per block; 0 = invalid) ----
if do_gap_mask
    grace = mean(intervals_all(isfinite(intervals_all))) / 2;
    if ~(isfinite(grace) && grace >= 0)
        grace = 0;
    end
    for b = unique(blocks_all)
        ix = find(blocks_all == b);
        ts_b = ts_all(ix);
        v_loc = find(ismember(ix, valid_idx));
        if isempty(v_loc)
            ts_jit(:, ix) = 0;
            continue
        end
        next_invalid = diff(v_loc) ~= 1;
        iv_starts = [0, ts_b(v_loc([next_invalid, true]))];
        iv_ends   = [ts_b(v_loc([true, next_invalid])), Inf];
        for iv = 1:numel(iv_starts)
            hit = ts_jit(:, ix) > iv_starts(iv) + grace & ...
                  ts_jit(:, ix) < iv_ends(iv)   - grace;
            col = ts_jit(:, ix);
            col(hit) = 0;
            ts_jit(:, ix) = col;
        end
        int_b = intervals_all(ix(v_loc));
        jitter_range = 2 * max(std(int_b), 0);
        if isfinite(jitter_range) && jitter_range > 0
            hit = ts_jit(:, ix) > max(ts_b) + jitter_range;
            col = ts_jit(:, ix);
            col(hit) = 0;
            ts_jit(:, ix) = col;
        end
    end
end

% ---- pack valid events only (N x n_valid) ----
Triggers.ts = ts_all(valid_idx);
Triggers.blocks = blocks_all(valid_idx);
Triggers.surrogate_ts = ts_jit(:, valid_idx);
Triggers.intervals = intervals_all(valid_idx);
Triggers.surrogate_intervals = [zeros(N, 1), diff(Triggers.surrogate_ts, 1, 2)];

end
