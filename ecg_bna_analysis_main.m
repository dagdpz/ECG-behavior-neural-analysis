function ecg_bna_analysis_main(project,version)
%ecg_bna_analysis_main('Pulv_bodysignal',{'ver_LS2'});

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script for LFP time frequency analysis
% Runs functions for reading processed LFP data, rejection of noise trials
% and task specific analysis using TFR
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% INITIALIZATION
% loop through settings file

BB_fields = {'Broa', 'BROA'};
cfg = ecg_bna_load_cfg(project, version);

%% Get info about sessions to be analysed
loaded=load(fullfile(cfg.fldr.epp, 'site_info.mat'));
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
            seed_filename=fullfile(cfg.fldr.seeds, ['seed_' num2str(sessions(ixs)) '.mat']);
            if exist(seed_filename,'file')
                loaded=load(seed_filename,'seed');
                seed=loaded.seed;
                rng(seed);
            else
                seed=rng;
                save(seed_filename,'seed');
            end

            % this section is in preparation for potential
            % rereferencing/denoising (load all channels together)... this
            % needs rework from how it was attempted to be done before
            % channels=unique([monkey_sites([monkey_sites.Session]==sessions(ixs)).Channel]);
            % for b=blocks
            %     BLOCK_PATH=[cfg.fldr.TDT site.Monkey '_phys' filesep num2str(site.Session) filesep 'Block-' num2str(b)];
            %     data = TDTbin2mat_working(BLOCK_PATH, 'EXCLUSIVELYREAD',{'Broa'},'STREAMSWITHLIMITEDCHANNELS',{'Broa'},'CHANNELS',channels);
            % end

            session_sites=monkey_sites([monkey_sites.Session]==sessions(ixs));
            blocks=unique([session_sites.Blocks]);

            behavior=[];
            for b=blocks
                D=load(fullfile(cfg.fldr.behavior, [monkey '_' num2str(sessions(ixs)) '_Block-' sprintf('%03d', b) '.mat']));
                behavior = [behavior D.block_payload]; %#ok<AGROW>
            end

            for e=1:numel(cfg.WINDOWS)
                Event = ecg_bna_get_events(cfg, monkey, sessions(ixs), behavior, e);
                Triggers.(cfg.WINDOWS(e).name)=ecg_bna_jitter_events(Event,cfg);
            end

            % session-level sampling (BB header only — no waveform load)
            BLOCK_PATH = fullfile(cfg.fldr.TDT, [monkey '_phys'], num2str(sessions(ixs)), ['Block-' num2str(blocks(1))]);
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
                    BLOCK_PATH = fullfile(cfg.fldr.TDT, [site.Monkey '_phys'], num2str(site.Session), ['Block-' num2str(b)]);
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
            
            clear site_prep site_triggers site_triggered session_triggers;
        end
    end
end

%% average across sessions
if cfg.process_population
    combine_monkeys_saved = cfg.combine_monkeys;

    if cfg.process_MUA
        for m = 1:numel(cfg.monkeys)
            cfg.monkey = cfg.monkeys{m};
            ecg_bna_compute_grand_avg_mua(cfg, 'all_sites');
        end
    end

    if cfg.process_LFP
        for m = 1:numel(cfg.monkeys)
            cfg.monkey = cfg.monkeys{m};
            ecg_bna_compute_grand_avg(cfg, 'all_sites');
        end
        cfg.combine_monkeys = 0;
        ecg_bna_population_comparisons(cfg);
        cfg.combine_monkeys = 1;
        ecg_bna_population_comparisons(cfg);
        cfg.combine_monkeys = combine_monkeys_saved;
    end
end
end
