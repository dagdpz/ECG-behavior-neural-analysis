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
trig.site_ID = local_site_field(site, {'Site_ID', 'site_ID'}, ...
    sprintf('%s_%d_ch%d', site.Monkey, site.Session, site.Channel));
trig.session = local_site_field(site, {'session', 'Session'}, ...
    sprintf('%s_%d', site.Monkey, site.Session));
trig.target = local_site_field(site, {'target', 'Target', 'Site_ID'}, '');

conditions_valid = true(size(cfg.CONDITIONS));

n_stream = numel(stream.raw);
ts_orig = stream.ts_native;
if strcmp(cfg.to_trigger, 'LFP')
    z_all = morlet_precompute_stream(stream.raw, ts_orig, stream.freq, cfg.lfp.n_cycles);
    z_band = hilbert_precompute_stream(stream.raw, ts_orig, stream.frequency_bands);
else
    z_all = [];
    z_band = [];
end

for e = 1:numel(cfg.WINDOWS)
    W = cfg.WINDOWS(e);
    event_name = W.name;
    width_raw = [floor(W.t_start_s * native_sr), ceil(W.t_end_s * native_sr)];
    n_span = width_raw(2) - width_raw(1) + 1;
    n_use = n_span - mod(n_span, bin_ts);
    width_native = [width_raw(1), width_raw(1) + n_use - 1];
    n_time = n_use / bin_ts;
    time = (width_native(1):bin_ts:width_native(2)) / native_sr;

    for cn = 1:length(cfg.CONDITIONS)
        trig.condition(cn).label = site_triggers.condition(cn).label;
        if ~isfield(site_triggers.condition(cn), 'event') ...
                || numel(site_triggers.condition(cn).event) < e ...
                || ~isfield(site_triggers.condition(cn).event(e), 'valid') ...
                || ~site_triggers.condition(cn).event(e).valid
            conditions_valid(cn) = false;
            trig.condition(cn).event(e) = nan_triggered_event( ...
                cfg, stream, time, event_name, 0);
            continue;
        end

        ev_trig = site_triggers.condition(cn).event(e);
        obs_trig = ev_trig.observed;
        sur_trig = ev_trig.surrogate;

        if isempty(obs_trig)
            trig.condition(cn).event(e) = nan_triggered_event( ...
                cfg, stream, time, event_name, ev_trig.ntrials);
            continue;
        end

        % prefer width used at trim time when present
        if isfield(ev_trig, 'width_native') && ~isempty(ev_trig.width_native)
            width_use = ev_trig.width_native;
            n_native = diff(width_use) + 1 - mod(diff(width_use) + 1, bin_ts);
            w = width_use(1) + (0:n_native - 1);
            n_time_use = n_native / bin_ts;
            time_use = (width_use(1):bin_ts:width_use(1) + n_native - 1) / native_sr;
        else
            width_use = width_native;
            n_native = diff(width_native) + 1 - mod(diff(width_native) + 1, bin_ts);
            w = width_native(1) + (0:n_native - 1);
            n_time_use = n_time;
            time_use = time;
        end

        epoch_idx = build_epoch_index(obs_trig, sur_trig);

        [observedD, surrogateD, sig, clz] = compute_event_native( ...
            stream, epoch_idx, w, bin_ts, n_time_use, cfg, z_all, z_band);
        normalized = normalize_triggered(observedD, surrogateD, cfg);
        [observedD, surrogateD, sig, normalized] = finalize_event_dims( ...
            observedD, surrogateD, sig, normalized);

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
            c1 = cfg.lfp.compare_conditions{ncomp}(1);
            c2 = cfg.lfp.compare_conditions{ncomp}(2);
            cond = [trig.condition(c1).label, '_', trig.condition(c2).label];
            if all(conditions_valid([c1, c2]))
                ev_temp = compare_per_site( ...
                    trig.condition(c1).event(e), trig.condition(c2).event(e), cfg);
                cmp_fns = fieldnames(ev_temp);
                for f = 1:numel(cmp_fns)
                    trig.(cond).event(e).(cmp_fns{f}) = ev_temp.(cmp_fns{f});
                end
                trig.(cond).event(e).normalized = normalize_triggered( ...
                    trig.(cond).event(e).observed, trig.(cond).event(e).surrogate, cfg);
            else
                trig.(cond).event(e).ntriggers = 0;
            end
            trig.(cond).event(e).event_name = event_name;
            trig.(cond).label = cond;
        end
    end
end

triggered_site_data = trig;
triggered_site_data.conditions_valid = conditions_valid;
save(fullfile(site_results_folder, [trig.site_ID '.mat']), 'triggered_site_data');

end


function val = local_site_field(site, names, default)
val = default;
for i = 1:numel(names)
    if isfield(site, names{i}) && ~isempty(site.(names{i}))
        val = site.(names{i});
        if isnumeric(val)
            val = num2str(val);
        end
        return
    end
end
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


function E = epoch_slice_at_bin(signal, trig, w_bin, n_stream)
%EPOCH_SLICE_AT_BIN  K x bin_ts (1 x N signal) or C x K x bin_ts (C x N).

trig = trig(:);
K = numel(trig);
w_bin = w_bin(:).';
idx = bsxfun(@plus, trig, w_bin);

if size(signal, 1) == 1
    signal = signal(:).';
    E = reshape(signal(idx), K, numel(w_bin));
    return;
end

C = size(signal, 1);
E = reshape(signal(:, idx(:)), C, K, numel(w_bin));

end


function [observed, surrogate, sig, clz] = compute_event_native( ...
    stream, epoch_idx, w, bin_ts, n_time, cfg, z_all, z_band)

n_perm = epoch_idx.P;
K_obs = epoch_idx.K;
K_sur = epoch_idx.K_sur;
n_stream = numel(stream.raw);
ts_orig = stream.ts_native;
raw = stream.raw(:).';

sig = struct();
clz = struct();

[obs_ev, sur_ev, perm_ev] = triggered_time_loop_real( ...
    raw, epoch_idx, w, bin_ts, n_time, n_stream);
[sig.evoked, clz.evoked] = test_vs_surrogate_means(perm_ev, obs_ev.mean);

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

[obs_tfr, sur_tfr, perm_pow, perm_itpc] = triggered_time_loop_analytic( ...
    z_all, epoch_idx, w, bin_ts, n_time, n_stream, K_obs);
observed.pow = obs_tfr.pow;
observed.itpc = obs_tfr.itpc;
observed.pha = obs_tfr.pha;
surrogate.pow = sur_tfr.pow;
surrogate.itpc = sur_tfr.itpc;
surrogate.pha = sur_tfr.pha;

[sig.pow, clz.pow]   = test_vs_surrogate_means(perm_pow, observed.pow.mean);
[sig.itpc, clz.itpc] = test_vs_surrogate_means(perm_itpc, observed.itpc.mean);

[obs_bp, sur_bp, perm_powbp, perm_itpcbp] = triggered_time_loop_analytic( ...
    z_band, epoch_idx, w, bin_ts, n_time, n_stream, K_obs);
observed.powbp = obs_bp.pow;
observed.itpcbp = obs_bp.itpc;
surrogate.powbp = sur_bp.pow;
surrogate.itpcbp = sur_bp.itpc;

[sig.powbp, clz.powbp]   = test_vs_surrogate_means(perm_powbp, observed.powbp.mean);
[sig.itpcbp, clz.itpcbp] = test_vs_surrogate_means(perm_itpcbp, observed.itpcbp.mean);
end


function [obs, sur, perm] = triggered_time_loop_real( ...
    signal, epoch_idx, w, bin_ts, n_time, n_stream)

n_perm = epoch_idx.P;

obs_mean = zeros(1, n_time, 'single');
obs_std = zeros(1, n_time, 'single');
obs_conf95 = zeros(2, n_time, 'single');
n_ok_vec = zeros(1, n_time);
perm = nan(n_perm, n_time, 'single');

for s = 1:n_time
    w_bin = w((s - 1) * bin_ts + (1:bin_ts));

    E_obs = epoch_slice_at_bin(signal, epoch_idx.obs_idx, w_bin, n_stream);
    E_bin = mean(E_obs, 2, 'omitnan');
    obs_mean(s) = single(mean(E_bin, 'omitnan'));
    obs_std(s) = single(std(E_bin, 0, 'omitnan'));
    obs_conf95(:, s) = single([prctile(E_bin, 97.5); prctile(E_bin, 2.5)]);
    n_ok_vec(s) = sum(~isnan(E_bin));

    for p = 1:n_perm
        E_sur = epoch_slice_at_bin(signal, epoch_idx.sur_idx(p, :), w_bin, n_stream);
        perm(p, s) = mean(mean(E_sur));
    end
end

obs = struct( ...
    'mean', obs_mean, ...
    'std', obs_std, ...
    'sterr', single(obs_std ./ sqrt(max(n_ok_vec, 1))), ...
    'conf95', obs_conf95);

sur = struct();
sur.mean = single(mean(perm, 1, 'omitnan'));
sur.std = single(std(perm, 0, 1, 'omitnan'));
sur.conf95 = single([prctile(perm, 97.5, 1); prctile(perm, 2.5, 1)]);

end


function [obs, sur, perm_pow, perm_itpc] = triggered_time_loop_analytic( ...
    signal, epoch_idx, w, bin_ts, n_time, n_stream, K_obs)
% Time-outer loop. Obs keeps per-trigger stats; sur reuses one E_sur per perm.

n_chan = size(signal, 1);
n_perm = epoch_idx.P;

pow_mean = zeros(n_chan, n_time, 'single');
pow_std = zeros(n_chan, n_time, 'single');
pow_conf95 = zeros(2, n_chan, n_time, 'single');
itpc_mean = zeros(n_chan, n_time, 'single');
itpc_std = zeros(n_chan, n_time, 'single');
itpc_sterr = zeros(n_chan, n_time, 'single');
pha_mean = zeros(n_chan, n_time, 'single');

perm_pow = nan(n_perm, n_chan, n_time, 'single');
perm_itpc = nan(n_perm, n_chan, n_time, 'single');
perm_pha = nan(n_perm, n_chan, n_time, 'single');

for s = 1:n_time
    w_bin = w((s - 1) * bin_ts + (1:bin_ts));
    E_obs = epoch_slice_at_bin(signal, epoch_idx.obs_idx, w_bin, n_stream);
    E_abs = abs(E_obs);

    pow_trig = mean(E_abs .^ 2, 3);
    pow_mean(:, s) = single(mean(pow_trig, 2, 'omitnan')).';
    pow_std(:, s) = single(std(pow_trig, 0, 2, 'omitnan')).';
    pow_conf95(:, :, s) = single([prctile(pow_trig, 97.5, 2)'; prctile(pow_trig, 2.5, 2)']);

    mu = squeeze(mean(E_obs./E_abs, 2, 'omitnan'));
    itpc_mean(:, s) = mean(abs(mu), 2, 'omitnan');
    se_itpc = sqrt(-2 * log(max(abs(mu), eps('single'))));
    itpc_std(:, s) = mean(se_itpc, 2, 'omitnan');
    itpc_sterr(:, s) = itpc_std(:, s) / sqrt(max(K_obs, 1));
    pha_mean(:, s) = angle(mean(mu, 2, 'omitnan'));
    
    for p = 1:n_perm
        E_sur = epoch_slice_at_bin(signal, epoch_idx.sur_idx(p, :), w_bin, n_stream);
        E_abs = abs(E_sur);
        perm_pow(p, :, s) = mean(mean(E_abs .^ 2, 3, 'omitnan'), 2, 'omitnan');
        mu_p = squeeze(mean(E_sur ./ E_abs, 2, 'omitnan'));
        perm_itpc(p, :, s) = mean(abs(mu_p), 2, 'omitnan');
        perm_pha(p, :, s) = angle(mean(mu_p, 2, 'omitnan'));
    end
end

obs = struct();
obs.pow = struct('mean', pow_mean, 'std', pow_std, 'conf95', pow_conf95);
obs.itpc = struct('mean', itpc_mean, 'std', itpc_std, 'sterr', itpc_sterr);
obs.pha = struct('mean', pha_mean, 'std', single(zeros(n_chan, n_time)));

sur = struct();
sur.pow = struct( ...
    'mean', single(squeeze(mean(perm_pow, 1, 'omitnan'))), ...
    'std', single(squeeze(std(perm_pow, 0, 1, 'omitnan'))), ...
    'conf95', single([squeeze(prctile(perm_pow, 97.5, 1)); squeeze(prctile(perm_pow, 2.5, 1))]));
sur.itpc = struct( ...
    'mean', single(squeeze(mean(perm_itpc, 1, 'omitnan'))), ...
    'std', single(squeeze(std(perm_itpc, 0, 1, 'omitnan'))));
sur.pha = struct( ...
    'mean', single(squeeze(mean(perm_pha, 1, 'omitnan'))), ...
    'std', single(squeeze(std(perm_pha, 0, 1, 'omitnan'))));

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


function [observed, surrogate, sig, normalized] = finalize_event_dims( ...
    observed, surrogate, sig, normalized)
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
            normalized.(parameter).mean = mean((realmean - shuffledmean), 1);
            normalized.(parameter).std = std((realmean - shuffledmean), 0, 1);
            normalized.(parameter).sterr = sterr((realmean - shuffledmean), 1);
        elseif strcmp(method, 'division')
            normalized.(parameter).mean = mean((realmean ./ shuffledmean), 1);
            normalized.(parameter).std = std((realmean ./ shuffledmean), 0, 1);
            normalized.(parameter).sterr = sterr((realmean ./ shuffledmean), 1);
        elseif strcmp(method, 'zscore')
            normalized.(parameter).mean = (realmean - shuffledmean) ./ shuffledstd;
            normalized.(parameter).std = realstd ./ shuffledstd;
            normalized.(parameter).sterr = realsterr ./ shuffledstd;
        elseif strcmp(method, 'not normalized')
            normalized.(parameter).mean = mean(realmean, 1);
            normalized.(parameter).std = realstd;
        end
    else
        realmean = observed.(parameter).mean;
        realstd = observed.(parameter).std;
        shuffledmean = surrogate.(parameter).mean;
        shuffledstd = surrogate.(parameter).std;
        if strcmp(method, 'subtraction')
            normalized.(parameter).mean = realmean - shuffledmean;
            normalized.(parameter).std = shuffledstd;
        elseif strcmp(method, 'division')
            normalized.(parameter).mean = realmean ./ shuffledmean;
            normalized.(parameter).std = realstd;
        elseif strcmp(method, 'zscore')
            normalized.(parameter).mean = (realmean - shuffledmean) ./ shuffledstd;
            normalized.(parameter).std = realstd ./ shuffledstd;
            if isfield(observed.(parameter), 'sterr') && isfield(surrogate.(parameter), 'std')
                normalized.(parameter).sterr = observed.(parameter).sterr ./ shuffledstd;
            end
        elseif strcmp(method, 'not normalized')
            normalized.(parameter).mean = realmean;
            normalized.(parameter).std = realstd;
        end
    end
end
end


function [significance, cluster_T] = test_vs_surrogate_means(sur, obsmean)
clusterthreshold = 0.05;
n_sur = size(sur, 1);
s_ix = 1:n_sur;
minsize = 3;
zThreshold = 1.96;

T_pos = cell(size(s_ix));
T_neg = cell(size(s_ix));
for s = s_ix
    dat_s = squeeze(sur(s, :, :));
    est_mean = squeeze(mean(sur(s_ix ~= s, :, :), 1));
    est_var = squeeze(var(sur(s_ix ~= s, :, :), 1));
    T_map = (dat_s - est_mean) ./ sqrt(est_var);

    sigpos = T_map > zThreshold;
    signeg = T_map < -zThreshold;

    CCpos = bwconncomp(sigpos);
    CCneg = bwconncomp(signeg);
    sumTpos = cellfun(@(x) sum(T_map(x)), CCpos.PixelIdxList);
    sumTneg = cellfun(@(x) sum(T_map(x)), CCneg.PixelIdxList);

    T_pos{s} = sort(sumTpos, 'descend');
    T_neg{s} = sort(sumTneg, 'ascend');
end

est_mean = squeeze(mean(sur, 1));
est_std = squeeze(std(sur, 0, 1));

T_pos_n_dims = cellfun(@numel, T_pos);
T_neg_n_dims = cellfun(@numel, T_neg);
T_pos_max_dim = max(T_pos_n_dims);
T_neg_max_dim = max(T_neg_n_dims);

T_pos_full = zeros(n_sur, T_pos_max_dim);
for dim = 1:T_pos_max_dim
    clus_idx = T_pos_n_dims >= dim;
    n = sum(clus_idx);
    T_pos_full(1:n, dim) = cellfun(@(x) x(dim), T_pos(clus_idx));
end
T_neg_full = zeros(n_sur, T_neg_max_dim);
for dim = 1:T_neg_max_dim
    clus_idx = T_neg_n_dims >= dim;
    n = sum(clus_idx);
    T_neg_full(1:n, dim) = cellfun(@(x) x(dim), T_neg(clus_idx));
end

T_map = (squeeze(obsmean) - est_mean) ./ est_std;

sigpos = T_map > zThreshold;
signeg = T_map < -zThreshold;

pos_clusters = bwconncomp(sigpos);
neg_clusters = bwconncomp(signeg);

numTpos = cellfun(@numel, pos_clusters.PixelIdxList);
numTneg = cellfun(@numel, neg_clusters.PixelIdxList);
pos_clusters.PixelIdxList(numTpos < minsize) = [];
neg_clusters.PixelIdxList(numTneg < minsize) = [];

sumTpos = cellfun(@(x) sum(T_map(x)), pos_clusters.PixelIdxList);
sumTneg = cellfun(@(x) sum(T_map(x)), neg_clusters.PixelIdxList);

[sumTpos, oi] = sort(sumTpos, 'descend');
pos_clusters.PixelIdxList = pos_clusters.PixelIdxList(oi);
[sumTneg, oi] = sort(sumTneg, 'ascend');
neg_clusters.PixelIdxList = neg_clusters.PixelIdxList(oi);

p_values_pos = zeros(1, numel(sumTpos));
for i = 1:min(T_pos_max_dim, numel(sumTpos))
    p_values_pos(i) = mean(T_pos_full(:, i) >= sumTpos(i));
    if p_values_pos(i) > clusterthreshold
        p_values_pos(1:numel(sumTpos) > i) = deal(1);
        break;
    end
end

p_values_neg = zeros(1, numel(sumTneg));
for i = 1:min(T_neg_max_dim, numel(sumTneg))
    p_values_neg(i) = mean(T_neg_full(:, i) <= sumTneg(i));
    if p_values_neg(i) > clusterthreshold
        p_values_neg(1:numel(sumTneg) > i) = deal(1);
        break;
    end
end

sigpixpos = vertcat(pos_clusters.PixelIdxList{p_values_pos < clusterthreshold});
sigpixneg = vertcat(neg_clusters.PixelIdxList{p_values_neg < clusterthreshold});

significance = zeros(size(obsmean));
significance(sigpixpos) = 1;
significance(sigpixneg) = -1;

cluster_T = [sumTpos(p_values_pos < clusterthreshold), sumTneg(p_values_neg < clusterthreshold)];
end


function difference = compare_per_site(C1, C2, cfg)
% Condition difference from observed summary stats only.

pthreshold = 0.05;
significance = struct();

switch cfg.to_trigger
    case 'LFP'
        FN = {'pow', 'powbp', 'evoked', 'pha', 'itpc', 'itpcbp'};
    case 'MUA'
        FN = {'evoked'};
    case 'ECG'
        FN = {'evoked'};
end

n1 = C1.observed.ntriggers;
n2 = C2.observed.ntriggers;

difference.time = C1.time;
difference.tfr_time = C1.tfr_time;
difference.observed.ntriggers = (n1 + n2) / 2;
difference.surrogate.ntriggers = 0;

for f = 1:numel(FN)
    fn = FN{f};

    m1 = C1.observed.(fn).mean;
    m2 = C2.observed.(fn).mean;
    s1 = C1.observed.(fn).std;
    s2 = C2.observed.(fn).std;

    if isfield(C1.observed.(fn), 'sterr') && ~isempty(C1.observed.(fn).sterr)
        se1 = C1.observed.(fn).sterr;
    else
        se1 = s1 ./ sqrt(max(n1, 1));
    end
    if isfield(C2.observed.(fn), 'sterr') && ~isempty(C2.observed.(fn).sterr)
        se2 = C2.observed.(fn).sterr;
    else
        se2 = s2 ./ sqrt(max(n2, 1));
    end

    diff_mean = m1 - m2;
    se_diff = sqrt(se1 .^ 2 + se2 .^ 2);

    difference.observed.(fn).mean = diff_mean;
    difference.observed.(fn).std = sqrt(s1 .^ 2 + s2 .^ 2);

    if ismember(fn, {'evoked', 'pow'})
        difference.observed.(fn).sterr = se_diff;
        difference.observed.(fn).conf95 = single([ ...
            diff_mean + 1.96 * se_diff; diff_mean - 1.96 * se_diff]);
    elseif isfield(C1.observed.(fn), 'sterr')
        difference.observed.(fn).sterr = se_diff;
    end

    difference.surrogate.(fn).mean = zeros(size(diff_mean), 'like', diff_mean);
    difference.surrogate.(fn).std = ones(size(diff_mean), 'like', diff_mean);
    if isfield(C1.observed.(fn), 'conf95')
        difference.surrogate.(fn).conf95 = zeros(size(C1.observed.(fn).conf95), 'like', diff_mean);
    end

    t_map = diff_mean ./ se_diff;
    df = (se1 .^ 2 + se2 .^ 2) .^ 2 ./ (se1 .^ 4 / max(n1 - 1, 1) + se2 .^ 4 / max(n2 - 1, 1));
    df(~isfinite(df) | df < 1) = 1;
    t_crit = tinv(1 - pthreshold / 2, df);

    sig = zeros(size(t_map), 'like', t_map);
    sig(t_map > t_crit) = 1;
    sig(t_map < -t_crit) = -1;
    sig(~isfinite(t_map)) = 0;
    significance.(fn) = sig;
end

difference.significance = significance;
difference.cluster_z_values = struct();

[difference.observed, difference.surrogate, difference.significance, ~] = ...
    finalize_event_dims(difference.observed, difference.surrogate, difference.significance, []);
end
