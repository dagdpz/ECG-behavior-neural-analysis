%% Pipeline-wide defaults for ecg_bna (loaded first in ecg_bna_analysis_main).
% Override order: this file → settings/<project>/general_project_settings.m
%                  → settings/<project>/<version>.m

cfg.root = 'Y:';

%% Run switches
cfg.process_per_session = 1;
cfg.process_population = 1;
cfg.process_LFP = 1;
cfg.process_MUA = 1;
cfg.process_ECG = 1;
cfg.plot_per_site = 1;

cfg.save_fig_format = {'png', 'pdf'};
cfg.jitter_method = 'uniform dithering';
cfg.n_permutations = 100;

cfg.combine_hemispheres = 0;
cfg.combine_monkeys = 0;
cfg.contra_ipsi_relative_to = 'Hemisphere';

%% LFP / triggered analysis (project/version usually override foi, timestep, bands)
cfg.lfp.filter = {0};
cfg.lfp.Reref = 0;
cfg.lfp.runICA = 0;
cfg.lfp.removeComplete = 1;
cfg.lfp.smoothWin = 5;
cfg.lfp.n_cycles = 6;
cfg.lfp.n_permutations = cfg.n_permutations;
cfg.lfp.min_triggers_per_condition = 5;
cfg.lfp.normalization = 'zscore';
% TDT-derived LFP is in V; scale once at BB→LFP so evoked is µV and power is µV^2.
cfg.lfp.volt_to_microvolt = 1e6;

% {{groupA, groupB}, ...} — condition index vectors pooled per group (e.g. {{[3 1], [4 2]}}).
cfg.lfp.compare_conditions = {};
cfg.lfp.compare_targets = {};
cfg.lfp.compare_itpc_circular = 0;
cfg.lfp.population_map_source = 'observed';

%% Population / grand average caching
cfg.population.reprocess_dat = 1;
cfg.population.reprocess_comparisons = 1;
cfg.population.start_freq_hz = 3.5;

cfg.grand_avg.reprocess_sites = 1;
cfg.grand_avg.reprocess_targets = 1;
cfg.grand_avg.plot = 1;
% Evoked shaded band in grand-avg plots: 'std' | 'sterr' (across-site, reprocess2).
cfg.grand_avg.evoked_errorbars = 'std';

%% Cluster inference (surrogate z-clusters, two-sample / circular permutation)
cfg.cluster.n_perm = 1000;       % label-shuffle permutations (two-sample / circular)
cfg.cluster.alpha = 0.05;        % cluster-level significance
cfg.cluster.p_threshold = 0.05;  % pixel-forming threshold (two-sample t maps)
cfg.cluster.z_threshold = 1.96;  % |z| cluster-forming (vs surrogates)
cfg.cluster.minsize = 3;         % minimum connected pixels per cluster

%% Plotting (per-site PDFs from ecg_bna_plot_triggered_site)
cfg.plot.site_methods = {'observed', 'surrogate', 'normalized'};
cfg.plot.sig_overlay_on = {'observed', 'surrogate', 'normalized'};  % significance outlines: observed maps only