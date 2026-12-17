function cfg = ecg_bna_load_cfg(project, version)
%ECG_BNA_LOAD_CFG  Merge pipeline settings and define output folders.
%
%   cfg = ecg_bna_load_cfg(project, version)
%
%   Loads (in order): settings/ecg_bna_pipeline_defaults.m
%                      settings/<project>/general_project_settings.m (optional)
%                      settings/<project>/<version>.m

ecg_bna_setup_path();

repo_root = fileparts(mfilename('fullpath'));
cfg = struct('project', project, 'version', version);

defaults_path = fullfile(repo_root, 'settings', 'ecg_bna_pipeline_defaults.m');
general_path = fullfile(repo_root, 'settings', project, 'general_project_settings.m');
version_path = fullfile(repo_root, 'settings', project, [version '.m']);
current_path=pwd;
cfg = local_run_settings(cfg, defaults_path);
cfg = local_run_settings(cfg, general_path);
cfg = local_run_settings(cfg, version_path);
cfg = local_define_folders(cfg);
cd(current_path);
end

function cfg = local_run_settings(cfg, script_path)
% Load a settings .m via cd+eval (assigns fields on cfg in script).

if ~isfile(script_path)
    error('ecg_bna_load_cfg:SettingsNotFound', 'Settings not found: %s', script_path);
end
[script_dir, script_name] = fileparts(script_path);
cdback = pwd;
cleanup = onCleanup(@() cd(cdback)); 
cd(script_dir);
eval(script_name); 
end

function cfg = local_define_folders(cfg)
% Project/version paths under cfg.root; mkdir cfg.fldr.*; save settings snapshot.

cfg.fldr.root = fullfile(cfg.root, 'Projects', cfg.project);

cfg.fldr.ECG_root = fullfile(cfg.fldr.root, 'ECG', cfg.version);
cfg.fldr.LFP_root = fullfile(cfg.fldr.root, 'LFP', cfg.version);
cfg.fldr.MUA_root = fullfile(cfg.fldr.root, 'MUA', cfg.version);

cfg.fldr.seeds = fullfile(cfg.fldr.ECG_root, 'seeds');
cfg.fldr.LFP_sessions = fullfile(cfg.fldr.LFP_root, 'Per_Session');
cfg.fldr.LFP_population = fullfile(cfg.fldr.LFP_root, 'Population');
cfg.fldr.LFP_sites = fullfile(cfg.fldr.LFP_root, 'Per_Site');
cfg.fldr.MUA_sessions = fullfile(cfg.fldr.MUA_root, 'Per_Session');
cfg.fldr.MUA_sites = fullfile(cfg.fldr.MUA_root, 'Per_Site');
cfg.fldr.MUA_population = fullfile(cfg.fldr.MUA_root, 'Population');

cfg.fldr.LFP_noise = cfg.fldr.LFP_root;
cfg.fldr.ECG_processed = fullfile(cfg.fldr.ECG_root, 'Processed ECG');
cfg.fldr.LFP_processed = fullfile(cfg.fldr.LFP_root, 'Processed LFP');

cfg.fldr.epp = fullfile(cfg.root, 'Projects', cfg.project, 'EPP', cfg.epp_version);
cfg.fldr.TDT = fullfile(cfg.root, 'Data', 'TDTtanks');
cfg.fldr.ECG = fullfile(cfg.root, 'Data', 'BodySignals', 'ECG_CAP');
cfg.fldr.behavior = fullfile(cfg.fldr.epp, 'behavior');

fldr_fns = fieldnames(cfg.fldr);
for f = 1:numel(fldr_fns)
    fn = fldr_fns{f};
    if ~exist(cfg.fldr.(fn), 'dir')
        mkdir(cfg.fldr.(fn));
    end
end

save(fullfile(cfg.fldr.ECG_root, ['settings_' char(string(cfg.version)) '.mat']), 'cfg');
end