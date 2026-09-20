function site_out = ecg_bna_prepare_site(site, cfg)
%PREPARE_SITE  Native-rate site stream for triggered analysis (no precomputed TFR).

rawname = lower(cfg.to_trigger);
origname = cfg.to_trigger;
samples_fn = [origname '_samples'];
ts_orig = cfg.ts_original;
bin_ts = max(1, round(cfg.lfp.timestep / ts_orig));

site_out = rmfield(site, {origname});
site_out.site_ID = site.site_ID;
site_out.session = site.site_ID(1:12);
site_out.target = site.target;
site_out.block = site.block;
site_out.recorded_hemisphere = upper(site.target(end));
site_out.(samples_fn) = site.(samples_fn);

if strcmp(cfg.to_trigger, 'MUA')
    rawstream = single(zscore(double(site.(origname)(:))'));
else
    if cfg.lfp.filter{1}
        rawstream = single(eegfilt(site.(origname)(:)', 1 / ts_orig, ...
            cfg.lfp.filter{2}, cfg.lfp.filter{3}));
    else
        rawstream = single(site.(origname)(:))';
    end
end

stream = struct();
stream.raw = single(rawstream);
stream.ts_native = ts_orig;
stream.native_sr = 1 / ts_orig;
stream.bin_ts = bin_ts;
stream.sr = 1 / (bin_ts * ts_orig);
stream.resampling_factor = bin_ts;

blocks = unique(site.block);
stream.n_samples_per_block = zeros(2, numel(blocks));
for b = 1:numel(blocks)
    B = blocks(b);
    stream.n_samples_per_block(:, b) = [B; sum(site.(samples_fn)(site.block == B))];
end

stream.freq = cfg.lfp.foi;
stream.frequency_bands = cfg.lfp.frequency_bands;
site_out.(rawname) = stream;

end