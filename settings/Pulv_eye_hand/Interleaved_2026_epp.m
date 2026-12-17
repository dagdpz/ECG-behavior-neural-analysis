%% Interleaved_eye_hand — version settings (overrides defaults + general_project_settings)
% EPP + site_info: Y:\Projects\Pulv_eye_hand\Interleaved_2026_epp\
% Run: ecg_bna_analysis_main('Pulv_eye_hand', 'Interleaved_2026_epp')

cfg.epp_version = 'Interleaved_2026_epp';
cfg.datasets = 3;  % sorted-neurons Set column (sessions from site_info.mat)

cfg.process_per_session = 0;
cfg.process_population = 1;
cfg.process_MUA = 1;
cfg.process_ECG = 0;
cfg.process_LFP = 1;
cfg.plot_per_site = 0;

cfg.monkeys = {'Linus', 'Flaffus'};

cfg.targets = {'dPulv'};
cfg.combine_hemispheres = 1;
cfg.combine_monkeys = 0;

%% LFP / MUA (Broa @ ~24.4 kHz on Interleaved tanks)
cfg.lfp.filter = {0};
cfg.lfp.bb.notch_filter1 = [49.9 50.1];
cfg.lfp.bb.notch_filter2 = [99.9 100.1];
cfg.lfp.bb.HP_filter = 1;
cfg.lfp.bb.LP_median_filter = 150;
cfg.lfp.bb.mua_lp_cutoff = 100;

cfg.lfp.foi = logspace(log10(2), log10(120), 60);
cfg.lfp.timestep = 25 / 1010;
cfg.lfp.frequency_bands = [1 3; 4 8; 8 14; 14 30; 30 50; 50 70; 70 120];
cfg.lfp.n_permutations = cfg.n_permutations;


cfg.grand_avg.reprocess_sites = 1;
cfg.grand_avg.reprocess_targets = 1;

% cfg.lfp.compare_conditions = {{[3 1], [4 2]}, {[2], [1]}, {[4], [3]}};