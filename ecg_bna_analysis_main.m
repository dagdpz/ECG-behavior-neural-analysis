function ecg_bna_analysis_main(project,version)
%ecg_bna_analysis_main('Pulv_bodysignal',{'ver_LS2'});

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script for LFP time frequency analysis
% Runs functions for reading processed LFP data, rejection of noise trials
% and task specific analysis using TFR
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% INITIALIZATION
% loop through settings file

cfg = [];
cfg.project = project;
cfg.version = version;
BB_fields={'Broa','BROA'};

repo_root = fileparts(mfilename('fullpath'));

run([repo_root filesep 'settings' filesep cfg.project filesep cfg.version '.m']);
cfg = ecg_bna_define_folders(cfg);

%% Get info about sessions to be analysed
loaded=load([cfg.fldr.epp filesep 'site_info.mat']);
site_info=loaded.site_info; clear loaded


%% per session processing..
if cfg.process_per_session
    for m=1:numel(cfg.monkeys)
        monkey=cfg.monkeys{m};
        monkey_sites=site_info(ismember({site_info.Monkey},monkey));
        sessions=unique([monkey_sites.Session]);

        for ixs = 1:length(sessions)
            % First make a seed for each session -> that way even if the
            % new sessions are added in a subsequent re-running, already
            % processed sessions are unaffected
            seed_filename=[cfg.fldr.seeds filesep 'seed_' str2double(sessions(ixs)) '.mat']; %% make seeds subfolder and add one per session
            if exist(seed_filename,'file')
                loaded=load(seed_filename,'seed');
                seed=loaded.seed;
                rng(seed);
            else
                seed=rng;
                save(seed_filename,'seed');
            end

            % this section is in preparation for potential
            % rereferencing/denoising (load all channels together)
            % channels=unique([monkey_sites([monkey_sites.Session]==sessions(ixs)).Channel]);
            % for b=blocks
            %     BLOCK_PATH=[cfg.fldr.TDT site.Monkey '_phys' filesep num2str(site.Session) filesep 'Block-' num2str(b)];
            %     data = TDTbin2mat_working(BLOCK_PATH, 'EXCLUSIVELYREAD',{'Broa'},'STREAMSWITHLIMITEDCHANNELS',{'Broa'},'CHANNELS',channels);
            % end


            % reading in actual TDT clock block starts (in seconds - inprecise, but that is irrelevant)
            % for B=blocks
            %     BLOCK_PATH=[cfg.fldr.TDT site.Monkey '_phys' filesep num2str(site.Session) filesep 'Block-' num2str(b)];
            %     data = TDTbin2mat_working(BLOCK_PATH, 'TYPE', {'EPOCS'});
            %     blockstart(B)=seconds(datetime(data.info.utcStartTime)-datetime('00:00:00'));
            % end
            % blockstart= blockstart- blockstart(1);


            session_sites=monkey_sites([monkey_sites.Session]==sessions(ixs));
            blocks=unique([session_sites.Blocks]);

            behavior=[];
            for b=blocks
                D=load([cfg.fldr.behavior monkey '_' num2str(sessions(ixs)) '_Block-' sprintf('%03d',b) '.mat']);
                behavior = [behavior D.block_payload]; %#ok<AGROW>
            end

            for e=1:numel(cfg.WINDOWS)
                Event=epp_get_events(cfg,monkey,sessions(ixs),behavior,e);
                Triggers.(cfg.WINDOWS(e).name)=ecg_bna_jitter(Event,cfg);
            end

            % session-level sampling (BB header only — no waveform load)
            BLOCK_PATH = [cfg.fldr.TDT monkey '_phys' filesep num2str(sessions(ixs)) filesep 'Block-' num2str(blocks(1))];
            heads = TDTbin2mat_working(BLOCK_PATH, 'HEADERS', 1);
            bb_name = intersect(BB_fields, fieldnames(heads.stores)); bb_name = bb_name{1};
            SR.fs_bb = heads.stores.(bb_name).fs;
            SR.sr_factor_LFP = round(SR.fs_bb / 1010);
            SR.sr_factor_MUA = round(SR.fs_bb / 505);
            SR.fs_LFP = SR.fs_bb / SR.sr_factor_LFP;
            SR.fs_MUA = SR.fs_bb / SR.sr_factor_MUA;

            for s=1:numel(session_sites)
                % Accumulate LFP and MUA from broadband (phys_preprocessing defs)
                site=session_sites(s);
                LFP = single([]);
                MUA = single([]); 
                n_samples_LFP =zeros(1,max(blocks));
                n_samples_MUA =zeros(1,max(blocks));
                for b = site.Blocks
                    BLOCK_PATH = [cfg.fldr.TDT site.Monkey '_phys' filesep num2str(site.Session) filesep 'Block-' num2str(b)];
                    data = TDTbin2mat_working(BLOCK_PATH, 'EXCLUSIVELYREAD', BB_fields, 'STREAMSWITHLIMITEDCHANNELS', BB_fields, 'CHANNELS', site.Channel);
                    bb_name = intersect(BB_fields, fieldnames(data.streams));
                    bb_stream = data.streams.(bb_name{1});
                    broadband = single(bb_stream.data(1, :));
                    [lfp_b, mua_b] = ecg_bna_broadband_to_lfp_mua(broadband, SR, cfg);

                    LFP = [LFP, lfp_b]; %#ok<AGROW>
                    MUA = [MUA, mua_b]; %#ok<AGROW>
                    n_samples_LFP(b) = numel(lfp_b); 
                    n_samples_MUA(b) = numel(mua_b); 
                end

                % time → concat sample indices in one step (per modality)
                %stream_triggers.LFP = ecg_bna_map_triggers_to_stream(Triggers, n_samples_LFP,site.Blocks,SR.fs_LFP);
                %stream_triggers.MUA = ecg_bna_map_triggers_to_stream(Triggers, n_samples_MUA,site.Blocks,SR.fs_MUA);
    
                if cfg.process_MUA
                    cfg.to_trigger='MUA';
                    S = ecg_bna_prepare_site_stream_triggers(Triggers, behavior, site, n_samples_MUA, SR.fs_MUA, cfg);
                    triggered_site_data = ecg_bna_compute_triggered_variables(MUA, S, SR.fs_MUA, site, cfg);
                    if cfg.plot_per_site
                        ecg_bna_plot_triggered_site(triggered_site_data, cfg);
                    end
                end

                if cfg.process_LFP
                    cfg.to_trigger='LFP';
                    S = ecg_bna_prepare_site_stream_triggers(Triggers, behavior, site, n_samples_LFP, SR.fs_LFP, cfg);
                    triggered_site_data = ecg_bna_compute_triggered_variables(LFP, S, SR.fs_LFP, site, cfg);
                    if cfg.plot_per_site
                        ecg_bna_plot_triggered_site(triggered_site_data, cfg);
                    end
                end



            end
            % if cfg.process_MUA || cfg.process_LFP
            %     fprintf('Analysing for session %s\n', [input(i).Monkey '_' input(i).Date]);
            %
            %     sitesdir=fileparts(input(i).Input_LFP{:});
            %     [sitefiles]=dir(input(i).Input_LFP{:});
            %
            %     % excluding sites and ICA correction
            %     if cfg.process_LFP && (cfg.lfp.Reref==1 || cfg.lfp.runICA==1)
            %         sr=unique([trials.TDT_LFPx_SR]);
            %         cfg.LFP_ts_original=1/sr;
            %         allSitesData = ecg_bna_remove_rawLFP_outliers(sitesdir,sitefiles,cfg,cfg.LFP_ts_original,sr,Triggers,blocks,blockstart);
            %         removed_sites = find(~ismember({sitefiles.name},{allSitesData.name}));
            %         if ~isempty(removed_sites)
            %             removed_sites_name = sitefiles(removed_sites).name;
            %             fprintf('\n\n removed_sites: %s\n',removed_sites_name);
            %         else
            %             fprintf('\n\n*****  NO site was removed ! *****\n\n');
            %         end
            %         sitefiles = allSitesData;
            %         clear allSitesData;
            %         %                 elseif (isfield(cfg.lfp, 'runICA') && cfg.lfp.runICA==0)
            %
            %         %                     smplTblfilename = fullfile([cfg.analyse_lfp_folder,filesep,...
            %         %                         cfg.session_info(i).Monkey(1:3),'_', cfg.session_info(i).Date , '_sampleTble_allSitesdata']);
            %         %                     load([smplTblfilename,'.mat']);
            %         %
            %         %                     sitefiles = allSitesData;
            %         %                     clear allSitesData;
            %     end

            clear site_prep site_triggers site_triggered session_triggers;
        end
    end
end

%% average across sessions
if cfg.process_population
    monkeys = unique({cfg.session_info.Monkey});
    cfg.monkey = [monkeys{:}];

    %        keys=ecg_bna_get_unit_list(cfg,0);
    %       cfg.site_IDS=keys.tuning_table(2:end,find_column_index(keys.tuning_table,'site_ID'));

    if cfg.process_MUA
        ecg_bna_compute_grand_avg_mua(cfg,'all');
    end

    if cfg.process_LFP
        %cfg.site_IDS = ecg_bna_get_R_peak_units(cfg);
        ecg_bna_compute_grand_avg(cfg,'all');
        cfg.combine_monkeys=0;
        ecg_bna_population_comparisons(cfg);
        cfg.combine_monkeys=1;
        ecg_bna_population_comparisons(cfg);
    end

    if cfg.process_spikes
        SPK_PSTH=load_stuff(input,cfg,'SPK_root_fldr','','per_unit','Output');
        %ecg_bna_avg_spike_histogram(SPK_PSTH,sessions_info, cfg);
        ecg_bna_avg_spike_histogram_clean(SPK_PSTH,cfg);
    end
end
end

function Out = load_stuff(sessions_info,cfg,subfolder,namepart,per,varname)
out_idx=0;
for i = 1:length(sessions_info)
    monkey=sessions_info(i).Monkey(1:3);

    results_folder = fullfile(cfg.(subfolder),per);
    file=dir(fullfile(results_folder, [namepart monkey '_' sessions_info(i).Date '*.mat']));
    for f=1:numel(file)
        out_idx=out_idx+1;
        to_load = load([results_folder filesep file(f).name],varname);
        Out(out_idx)=to_load.(varname);
    end
end
end

