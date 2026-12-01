function cfg = ecg_bna_define_folders(cfg)



%% simply defines fodlers and subfolders and creates them

cfg.fldr.root     = [cfg.root,filesep,'Projects',filesep,cfg.project];

cfg.fldr.ECG_root      = fullfile(cfg.fldr.root, 'ECG', num2str(cfg.version));
cfg.fldr.LFP_root      = fullfile(cfg.fldr.root, 'LFP', num2str(cfg.version));
cfg.fldr.MUA_root      = fullfile(cfg.fldr.root, 'MUA', num2str(cfg.version));

cfg.fldr.seeds         = fullfile(cfg.fldr.ECG_root,'seeds');
cfg.fldr.LFP_sessions  = fullfile(cfg.fldr.LFP_root, 'Per_Session');
cfg.fldr.LFP_population= fullfile(cfg.fldr.LFP_root, 'Population');
cfg.fldr.LFP_sites     = fullfile(cfg.fldr.LFP_root, 'Per_Site');
cfg.fldr.MUA_sessions  = fullfile(cfg.fldr.MUA_root, 'Per_Session');
cfg.fldr.MUA_sites     = fullfile(cfg.fldr.MUA_root, 'Per_Site');
cfg.fldr.MUA_population= fullfile(cfg.fldr.MUA_root, 'Population');


cfg.fldr.LFP_noise= cfg.fldr.LFP_root;                            % folder to save noise rejection results
cfg.fldr.ECG_processed     = [cfg.fldr.ECG_root filesep 'Processed ECG'];  % folder to save ecg processing results
cfg.fldr.LFP_processed     = [cfg.fldr.LFP_root filesep 'Processed LFP'];  % folder to save lfp processing results

cfg.fldr.epp = [cfg.root,filesep,'Projects',filesep,cfg.project,filesep,cfg.epp_version filesep];
cfg.fldr.TDT = [cfg.root,filesep,'Data',filesep,'TDTtanks',filesep];
cfg.fldr.ECG = [cfg.root,filesep,'Data',filesep,'BodySignals',filesep,'ECG_CAP' filesep];
cfg.fldr.behavior = [cfg.fldr.epp 'behavior' filesep];

fldr_FNs=fieldnames(cfg.fldr);
for f=1:numel(fldr_FNs)
    FN=fldr_FNs{f};
    if ~exist(cfg.fldr.(FN), 'dir')
        mkdir(cfg.fldr.(FN));
    end
end

% 
% cumulative_blocks=0;
% for m=1:numel(cfg.monkeys)
%     monkey=cfg.monkeys{m};
%     for s=1:numel(cfg.sessions{m})
%         date=num2str(cfg.sessions{m}(s));
%         blockfiles=dir([cfg.fldr.epp 'behavior' filesep monkey '_' date '*.mat']);
%         blockfiles={blockfiles.name};
%         for b=1:numel(blockfiles)
%             cumulative_blocks=cumulative_blocks+1;
%             Block=str2double(blockfiles{b}(end-6:end-4));
% 
%             cfg.input(cumulative_blocks) = ...
%                 struct('Monkey',   monkey, ...
%                 'Date',           date, ...
%                 'ECG',            [cfg.fldr.ECG filesep monkey filesep date '_ecg_cap.mat'], ...
%                 'behavior',       blockfiles{b},...
%                 'LFP',            [cfg.fldr.TDT monkey '_phys' filesep date filesep 'Block-' num2str(Block)]);
%         end
%     end
% end


% save settings struct
save(fullfile(cfg.fldr.ECG_root, ['settings_' num2str(cfg.version) '.mat']), 'cfg');
end

