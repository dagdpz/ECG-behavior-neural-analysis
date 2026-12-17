function triggered_site_data = ecg_bna_compute_triggered_variables(raw, site_triggers, fs, site, cfg)
%COMPUTE_TRIGGERED_VARIABLES  Triggered averages from a concat LFP/MUA stream.
%
%   triggered_site_data = ecg_bna_compute_triggered_variables(raw, site_triggers, fs, site, cfg)
%
%   raw           - 1 x N concat stream (LFP or MUA)
%   site_triggers - from ecg_bna_prepare_site_stream_triggers
%   fs            - sampling rate of raw (Hz)
%   site          - site_info row (IDs / target / hemisphere)
%   cfg           - .to_trigger, .WINDOWS, .CONDITIONS, .lfp.*, .fldr.*

site_results_folder = cfg.fldr.([cfg.to_trigger '_sites']);

% stream metadata previously built by prepare_site
stream = struct();
stream.raw = single(raw(:).');
stream.native_sr = fs;
stream.ts_native = 1 / fs;
stream.bin_ts = max(1, round(cfg.lfp.timestep * fs));
stream.freq = cfg.lfp.foi;
stream.frequency_bands = cfg.lfp.frequency_bands;

bin_ts = stream.bin_ts;
native_sr = stream.native_sr;

trig = struct();
trig.condition = struct();
trig.site_ID = site.Site_ID;
trig.session = sprintf('%s_%d', site.Monkey, site.Session);
trig.target = site.Target;
trig.hemisphere = site.Hemisphere;

% conditions_valid(cn, e): per condition × WINDOW
n_cond = numel(cfg.CONDITIONS);
n_win = numel(cfg.WINDOWS);
conditions_valid = false(n_cond, n_win);

n_stream = numel(stream.raw);
ts_orig = stream.ts_native;
if strcmp(cfg.to_trigger, 'LFP')
    z_all = morlet_precompute_stream(stream.raw, ts_orig, stream.freq, cfg.lfp.n_cycles);
    z_band = hilbert_precompute_stream(stream.raw, ts_orig, stream.frequency_bands);
else
    z_all = [];
    z_band = [];
end

for e = 1:n_win
    W = cfg.WINDOWS(e);
    event_name = W.name;
    % Same bin-edge-at-zero alignment as ecg_bna_prepare_site_stream_triggers.
    width_raw = [floor(W.t_start_s * native_sr), ceil(W.t_end_s * native_sr)];
    w_lo = floor(width_raw(1) / bin_ts) * bin_ts;
    n_native = ceil((width_raw(2) - w_lo + 1) / bin_ts) * bin_ts;
    width_native = [w_lo, w_lo + n_native - 1];
    n_time = n_native / bin_ts;
    time = (width_native(1):bin_ts:width_native(2)) / native_sr;

    for cn = 1:n_cond
        trig.condition(cn).label = site_triggers.condition(cn).label;
        if ~site_triggers.condition(cn).event(e).valid
            trig.condition(cn).event(e) = nan_triggered_event(cfg, stream, time, event_name, 0);
            continue;
        end

        ev_trig = site_triggers.condition(cn).event(e);
        obs_trig = ev_trig.observed;
        sur_trig = ev_trig.surrogate;

        if isempty(obs_trig)
            trig.condition(cn).event(e) = nan_triggered_event(cfg, stream, time, event_name, ev_trig.ntrials);
            continue;
        end

        % prefer width used at trim time when present
        %if isfield(ev_trig, 'width_native') && ~isempty(ev_trig.width_native)
            width_use = ev_trig.width_native;
            n_native = diff(width_use) + 1 - mod(diff(width_use) + 1, bin_ts);
            w = width_use(1) + (0:n_native - 1);
            n_time_use = n_native / bin_ts;
            time_use = (width_use(1):bin_ts:width_use(1) + n_native - 1) / native_sr;
        % else
        %     width_use = width_native;
        %     n_native = diff(width_native) + 1 - mod(diff(width_native) + 1, bin_ts);
        %     w = width_native(1) + (0:n_native - 1);
        %     n_time_use = n_time;
        %     time_use = time;
        % end

        epoch_idx = build_epoch_index(obs_trig, sur_trig);

        [observedD, surrogateD, sig, clz] = compute_event_native(stream, epoch_idx, w, bin_ts, n_time_use, cfg, z_all, z_band);
        normalized = normalize_triggered(observedD, surrogateD, cfg);
        [observedD, surrogateD, sig, normalized] = finalize_event_dims(observedD, surrogateD, sig, normalized);

        conditions_valid(cn, e) = true;
        trig.condition(cn).event(e).trials = ev_trig.trials;
        trig.condition(cn).event(e).ntrials = ev_trig.ntrials;
        trig.condition(cn).event(e).event_name = event_name;
        trig.condition(cn).event(e).time = time_use;
        trig.condition(cn).event(e).tfr_time = time_use;
        trig.condition(cn).event(e).observed = observedD;
        trig.condition(cn).event(e).surrogate = surrogateD;
        trig.condition(cn).event(e).normalized = normalized;
        trig.condition(cn).event(e).significance = sig;
        trig.condition(cn).event(e).cluster_z_values = clz;
    end

    if ~isempty(cfg.lfp.compare_conditions)
        for ncomp = 1:numel(cfg.lfp.compare_conditions)
            pair = cfg.lfp.compare_conditions{ncomp};
            idxA = pair{1}(:).';
            idxB = pair{2}(:).';
            all_idx = [idxA, idxB];
            labsA = {trig.condition(idxA).label};
            labsB = {trig.condition(idxB).label};
            comp_label = [strjoin(labsA, '&'), '_vs_', strjoin(labsB, '&')];
            cond = matlab.lang.makeValidName(comp_label, 'ReplacementStyle', 'underscore');
            if all(conditions_valid(all_idx, e))
                ev_temp = ecg_bna_compare_conditions_per_site(stream, site_triggers, idxA, idxB, e, width_native, bin_ts, n_time, cfg,z_all, z_band, trig.condition(idxA), trig.condition(idxB));
                cmp_fns = fieldnames(ev_temp);
                for f = 1:numel(cmp_fns)
                    trig.(cond).event(e).(cmp_fns{f}) = ev_temp.(cmp_fns{f});
                end
            else
                trig.(cond).event(e) = nan_triggered_event(cfg, stream, time, event_name, 0);
            end
            trig.(cond).event(e).event_name = event_name;
            trig.(cond).label = comp_label;
        end
    end
end

triggered_site_data = trig;
triggered_site_data.conditions_valid = conditions_valid;
save(fullfile(site_results_folder, [trig.site_ID '.mat']), 'triggered_site_data');

end


function epoch_idx = build_epoch_index(obs_trig, sur_trig)
%BUILD_EPOCH_INDEX  Integer trigger tables: obs_idx [1 x K], sur_idx [P x K], 0 = invalid.

obs_trig = obs_trig(:).';
epoch_idx.obs_idx = obs_trig;
epoch_idx.sur_idx = sur_trig;
epoch_idx.K = numel(obs_trig);
epoch_idx.K_sur = size(sur_trig, 2);
epoch_idx.P = size(sur_trig, 1);

end


function [observed, surrogate, sig, clz] = compute_event_native(stream, epoch_idx, w, bin_ts, n_time, cfg, z_all, z_band)

n_perm = epoch_idx.P;
K_obs = epoch_idx.K;
K_sur = epoch_idx.K_sur;
n_stream = numel(stream.raw);
ts_orig = stream.ts_native;
raw = stream.raw(:).';

sig = struct();
clz = struct();

[obs_ev, sur_ev, perm_ev] = ecg_bna_triggered_time_loop_real( ...
    raw, epoch_idx, w, bin_ts, n_time, n_stream);
[sig.evoked, clz.evoked] = ecg_bna_cluster_test_vs_surrogates(perm_ev, obs_ev.mean, cfg);

observed = struct('ntriggers', K_obs, 'evoked', obs_ev);
surrogate = struct('ntriggers', K_sur, ...
    'evoked', struct( ...
    'mean', sur_ev.mean(:)', ...
    'std', sur_ev.std(:)', ...
    'sterr', zeros(1, n_time, 'single'), ...
    'conf95', sur_ev.conf95));

if strcmp(cfg.to_trigger, 'MUA')
    return;
end

n_freq = numel(stream.freq);
n_band = size(stream.frequency_bands, 1);

observed.pow    = struct('mean', zeros(n_freq, n_time, 'single'), 'std', zeros(n_freq, n_time, 'single'), 'conf95', zeros(2, n_freq, n_time, 'single'));
observed.itpc   = struct('mean', zeros(n_freq, n_time, 'single'), 'std', zeros(n_freq, n_time, 'single'));
observed.pha    = struct('mean', zeros(n_freq, n_time, 'single'), 'std', zeros(n_freq, n_time, 'single'), 'conf95', zeros(2, n_freq, n_time, 'single'));
surrogate.pow   = struct('mean', zeros(n_freq, n_time, 'single'), 'std', zeros(n_freq, n_time, 'single'), 'conf95', zeros(2, n_freq, n_time, 'single'));
surrogate.itpc  = struct('mean', zeros(n_freq, n_time, 'single'), 'std', zeros(n_freq, n_time, 'single'));
surrogate.pha   = struct('mean', zeros(n_freq, n_time, 'single'), 'std', zeros(n_freq, n_time, 'single'), 'conf95', zeros(2, n_freq, n_time, 'single'));
observed.powbp  = struct('mean', zeros(n_band, n_time, 'single'), 'std', zeros(n_band, n_time, 'single'), 'conf95', zeros(2, n_band, n_time, 'single'));
observed.itpcbp = struct('mean', zeros(n_band, n_time, 'single'), 'std', zeros(n_band, n_time, 'single'));
surrogate.powbp = struct('mean', zeros(n_band, n_time, 'single'), 'std', zeros(n_band, n_time, 'single'), 'conf95', zeros(2, n_band, n_time, 'single'));
surrogate.itpcbp= struct('mean', zeros(n_band, n_time, 'single'), 'std', zeros(n_band, n_time, 'single'));

sig.powbp   = false(n_band, n_time);
sig.itpcbp  = false(n_band, n_time);
clz.powbp   = {};
clz.itpcbp  = {};

[obs_tfr, sur_tfr, perm_pow, perm_itpc] = ecg_bna_triggered_time_loop_analytic(z_all, epoch_idx, w, bin_ts, n_time, n_stream, K_obs);
observed.pow = obs_tfr.pow;
observed.itpc = obs_tfr.itpc;
observed.pha = obs_tfr.pha;
surrogate.pow = sur_tfr.pow;
surrogate.itpc = sur_tfr.itpc;
surrogate.pha = sur_tfr.pha;

[sig.pow, clz.pow]   = ecg_bna_cluster_test_vs_surrogates(perm_pow,  observed.pow.mean,  cfg);
[sig.itpc, clz.itpc] = ecg_bna_cluster_test_vs_surrogates(perm_itpc, observed.itpc.mean, cfg);

[obs_bp, sur_bp, perm_powbp, perm_itpcbp] = ecg_bna_triggered_time_loop_analytic(z_band, epoch_idx, w, bin_ts, n_time, n_stream, K_obs);
observed.powbp = obs_bp.pow;
observed.itpcbp = obs_bp.itpc;
surrogate.powbp = sur_bp.pow;
surrogate.itpcbp = sur_bp.itpc;

[sig.powbp, clz.powbp]   = ecg_bna_cluster_test_vs_surrogates(perm_powbp,  observed.powbp.mean,  cfg);
[sig.itpcbp, clz.itpcbp] = ecg_bna_cluster_test_vs_surrogates(perm_itpcbp, observed.itpcbp.mean, cfg);
end


function ev = nan_triggered_event(cfg, stream, time, event_name, ntrials)
% Placeholder event struct (NaN data) for skipped conditions.

n_time = numel(time);
time = single(time(:)');

ev = struct();
ev.trials = [];
ev.ntrials = ntrials;
ev.event_name = event_name;
ev.time = time;
ev.tfr_time = time;

observed = struct('ntriggers', 0);
surrogate = struct('ntriggers', 0);

observed.evoked = struct( ...
    'mean', single(nan(1, n_time)), 'std', single(nan(1, n_time)), ...
    'sterr', single(nan(1, n_time)), 'conf95', single(nan(2, n_time)));
surrogate.evoked = observed.evoked;

sig = struct();
clz = struct();

if strcmp(cfg.to_trigger, 'LFP')
    n_freq = numel(stream.freq);
    n_band = size(stream.frequency_bands, 1);
    nan_specs = { ...
        'pow',    n_freq, true; ...
        'itpc',   n_freq, false; ...
        'pha',    n_freq, true; ...
        'powbp',  n_band, true; ...
        'itpcbp', n_band, false};
    for k = 1:size(nan_specs, 1)
        fn = nan_specs{k, 1};
        n2 = nan_specs{k, 2};
        wc = nan_specs{k, 3};
        observed.(fn).mean = single(nan(n2, n_time));
        observed.(fn).std = single(nan(n2, n_time));
        surrogate.(fn).mean = single(nan(n2, n_time));
        surrogate.(fn).std = single(nan(n2, n_time));
        if wc
            observed.(fn).conf95 = single(nan(2, n2, n_time));
            surrogate.(fn).conf95 = single(nan(2, n2, n_time));
        end
    end

    sig.pow = false(n_freq, n_time);
    sig.itpc = false(n_freq, n_time);
    sig.pha = false(n_freq, n_time);
    sig.powbp = false(n_band, n_time);
    sig.itpcbp = false(n_band, n_time);
    sig.evoked = false(1, n_time);

    clz.pow = {};
    clz.itpc = {};
    clz.pha = {};
    clz.powbp = cell(1, n_band);
    clz.itpcbp = cell(1, n_band);
    clz.evoked = {};
else
    sig.evoked = false(1, n_time);
    clz.evoked = {};
end

ev.observed = observed;
ev.surrogate = surrogate;
ev.normalized = normalize_triggered(observed, surrogate, cfg);
[ev.observed, ev.surrogate, sig, ev.normalized] = finalize_event_dims( ...
    observed, surrogate, sig, ev.normalized);
ev.significance = sig;
ev.cluster_z_values = clz;
end


function [observed, surrogate, sig, normalized] = finalize_event_dims(observed, surrogate, sig, normalized)
% Drop leading batch dim [1 x F x T] -> [F x T] for plots.

trace_fields = {'evoked', 'pow', 'itpc', 'pha', 'powbp', 'itpcbp'};
stat_fields = {'mean', 'std', 'sterr'};
blocks = {observed, surrogate};
if nargin > 3 && ~isempty(normalized)
    blocks{3} = normalized;
end

for b = 1:numel(blocks)
    block = blocks{b};
    if ~isstruct(block)
        continue;
    end
    for fi = 1:numel(trace_fields)
        fn = trace_fields{fi};
        if ~isfield(block, fn) || ~isstruct(block.(fn))
            continue;
        end
        for si = 1:numel(stat_fields)
            sf = stat_fields{si};
            if ~isfield(block.(fn), sf)
                continue;
            end
            x = block.(fn).(sf);
            if isnumeric(x) && ndims(x) >= 3 && size(x, 1) == 1
                block.(fn).(sf) = reshape(x, size(x, 2), size(x, 3));
            end
        end
    end
    blocks{b} = block;
end

observed = blocks{1};
surrogate = blocks{2};
if numel(blocks) > 2
    normalized = blocks{3};
end

if isstruct(sig)
    fns = fieldnames(sig);
    for i = 1:numel(fns)
        x = sig.(fns{i});
        if isnumeric(x) && ndims(x) >= 3 && size(x, 1) == 1
            sig.(fns{i}) = reshape(x, size(x, 2), size(x, 3));
        end
    end
end
end


function z = hilbert_precompute_stream(raw, ts_orig, frequency_bands)
%HILBERT_PRECOMPUTE_STREAM  Bandpass + Hilbert for all bands [B x N].

n_band = size(frequency_bands, 1);
n_data = numel(raw);
z = zeros(n_band, n_data, 'single');
for b = 1:n_band
    z(b, :) = hilbert_band_stream(raw, ts_orig, frequency_bands(b, :));
end

end


function z = morlet_precompute_stream(raw, ts_orig, frequencies, n_cycles_max)
%MORLET_PRECOMPUTE_STREAM  Shared wavelet grid (all freqs), output aligned to numel(raw).

[~, s_vec, morlet_border] = ecg_bna_morlet_cycles(frequencies, n_cycles_max);
wavelet_time = -morlet_border:ts_orig:morlet_border;
half_wl = ceil(numel(wavelet_time) / 2);

raw_d = double(raw(:).');
n_data = numel(raw_d);
n_conv = numel(wavelet_time) + n_data;
n_pow2 = pow2(nextpow2(n_conv));
dataft = fft(raw_d, n_pow2);

n_freq = numel(frequencies);
z = zeros(n_freq, n_data, 'single');
for f = 1:n_freq
    wavelet = (ts_orig / (s_vec(f) * sqrt(2 * pi))) ...
        .* exp(2 * 1i * pi * frequencies(f) .* wavelet_time) ...
        .* exp(-wavelet_time .^ 2 ./ (2 * (s_vec(f) ^ 2)));
    datconv = ifft(fft(wavelet, n_pow2) .* dataft);
    dat = datconv(1:n_conv);
    dat = dat(half_wl + 1:end - half_wl);
    z(f, :) = single(align_stream_length(dat, n_data));
end

end


function x = align_stream_length(x, n_target)
% Center-crop or zero-pad 1 x N vector to n_target samples.

x = x(:).';
if numel(x) > n_target
    d = numel(x) - n_target;
    x = x(floor(d / 2) + 1:floor(d / 2) + n_target);
elseif numel(x) < n_target
    d = n_target - numel(x);
    x = [zeros(1, floor(d / 2)), x, zeros(1, d - floor(d / 2))];
end

end


function analytic = hilbert_band_stream(raw, ts_orig, band)
% Bandpass (Butterworth) + Hilbert on native-rate stream.

[u, v] = butter(3, 2 * band * ts_orig);
dat = filtfilt(u, v, double(raw(:))');
analytic = single(hilbert(dat));
end


function normalized = normalize_triggered(observed, surrogate, cfg)
method = cfg.lfp.normalization;
e0 = eps('single');

switch cfg.to_trigger
    case 'LFP'
        parameters = {'pow', 'itpc', 'evoked', 'itpcbp', 'powbp', 'pha'};
    case 'MUA'
        parameters = {'evoked'};
    case 'ECG'
        parameters = {'evoked'};
end

for p = 1:numel(parameters)
    parameter = parameters{p};
    if ismember(parameter, {'evoked'})
        realmean = squeeze(observed.(parameter).mean);
        realstd = squeeze(observed.(parameter).std);
        realsterr = squeeze(observed.(parameter).sterr);
        shuffledmean = squeeze(surrogate.(parameter).mean);
        shuffledstd = squeeze(surrogate.(parameter).std);
        if size(shuffledmean, 2) ~= size(realmean, 2)
            shuffledmean = shuffledmean';
            shuffledstd = shuffledstd';
        end

        if strcmp(method, 'subtraction')
            normalized.(parameter).mean = realmean - shuffledmean;
            normalized.(parameter).std = realstd;
            normalized.(parameter).sterr = realsterr;
        elseif strcmp(method, 'division')
            den = sign(shuffledmean) .* max(abs(shuffledmean), e0);
            den(shuffledmean == 0) = e0;
            normalized.(parameter).mean = realmean ./ den;
            normalized.(parameter).std = realstd ./ den;
            normalized.(parameter).sterr = realsterr ./ den;
        elseif strcmp(method, 'zscore')
            den = max(shuffledstd, e0);
            normalized.(parameter).mean = (realmean - shuffledmean) ./ den;
            normalized.(parameter).std = realstd ./ den;
            normalized.(parameter).sterr = realsterr ./ den;
        elseif strcmp(method, 'not normalized')
            normalized.(parameter).mean = realmean;
            normalized.(parameter).std = realstd;
            normalized.(parameter).sterr = realsterr;
        end
    else
        realmean = observed.(parameter).mean;
        realstd = observed.(parameter).std;
        shuffledmean = surrogate.(parameter).mean;
        shuffledstd = surrogate.(parameter).std;
        has_sterr = isfield(observed.(parameter), 'sterr');
        if has_sterr
            realsterr = observed.(parameter).sterr;
        end
        if strcmp(method, 'subtraction')
            normalized.(parameter).mean = realmean - shuffledmean;
            normalized.(parameter).std = realstd;
            if has_sterr
                normalized.(parameter).sterr = realsterr;
            end
        elseif strcmp(method, 'division')
            den = sign(shuffledmean) .* max(abs(shuffledmean), e0);
            den(shuffledmean == 0) = e0;
            normalized.(parameter).mean = realmean ./ den;
            normalized.(parameter).std = realstd ./ den;
            if has_sterr
                normalized.(parameter).sterr = realsterr ./ den;
            end
        elseif strcmp(method, 'zscore')
            den = max(shuffledstd, e0);
            normalized.(parameter).mean = (realmean - shuffledmean) ./ den;
            normalized.(parameter).std = realstd ./ den;
            if has_sterr
                normalized.(parameter).sterr = realsterr ./ den;
            end
        elseif strcmp(method, 'not normalized')
            normalized.(parameter).mean = realmean;
            normalized.(parameter).std = realstd;
            if has_sterr
                normalized.(parameter).sterr = realsterr;
            end
        end
    end
end
end


