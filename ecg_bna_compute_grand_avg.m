function tar = ecg_bna_compute_grand_avg(cfg,withunits)

reprocess = cfg.grand_avg.reprocess_sites;
reprocess2 = cfg.grand_avg.reprocess_targets;
plotit = cfg.grand_avg.plot;
fileName_sites = fullfile([cfg.fldr.LFP_root filesep cfg.monkey ,'_Triggered_target_wise_Grand_grand_avg_sessions_sites',withunits,'.mat']);
fileName_targets = fullfile([cfg.fldr.LFP_root filesep cfg.monkey,'_Triggered_target_wise_Grand_grand_avg_sessions_targets',withunits,'.mat']);

if reprocess
    data_path = cfg.fldr.LFP_sites;
    all_lfp_data = dir(fullfile(data_path, '*.mat'));
    sites = struct;
    s = 0;
    for f = 1:length(all_lfp_data)
        load(fullfile(data_path, all_lfp_data(f).name))
        session = triggered_site_data.session;
        site_ID = triggered_site_data.site_ID;
        if isfield(cfg, 'monkey') && ~isempty(cfg.monkey)
            prefix = cfg.monkey(1:min(3, numel(cfg.monkey)));
            if ~contains(site_ID, prefix, 'IgnoreCase', true)
                continue;
            end
        end
        switch withunits
            case 'w_units'
                if ~ismember(site_ID,cfg.site_IDS)
                    continue
                end
            case 'wo_units'
                if ismember(site_ID,cfg.site_IDS)
                    continue
                end
            case 'all_sites'
        end
        s=s+1;
        sites(s).site_ID = site_ID;
        sites(s).target = triggered_site_data.target;
        if isfield(triggered_site_data, 'hemisphere')
            sites(s).hemisphere = triggered_site_data.hemisphere;
        end
        sites(s).conditions_valid = triggered_site_data.conditions_valid;
        
        for c = 1:length(triggered_site_data.condition)
            con = triggered_site_data.condition(c);
            for e = 1:numel(cfg.WINDOWS)
                if numel(con.event) < e
                    continue;
                end
                event = con.event(e);

                time      = event.time;         
                itpcbp    = squeeze(event.normalized.itpcbp.mean);
                powerbp   = squeeze(event.normalized.powbp.mean);
                
                % timepoints of max calculations
                add_index=[0:size(itpcbp,1)-1]'*size(itpcbp,2);
                [~,max_itpcbp_idx] = max(abs(itpcbp),[],2);
                max_itpcbp_time=time(max_itpcbp_idx)';
                tmp=itpcbp';
                max_itpcbp=tmp(max_itpcbp_idx+add_index);
                [~,max_powbp_idx] = max(abs(powerbp),[],2);
                tmp=powerbp';
                max_powbp=tmp(max_powbp_idx+add_index);
                max_powbp_time=time(max_powbp_idx)';
                
                sites(s).condition(c).event(e).max_itpcbp_time = max_itpcbp_time;
                sites(s).condition(c).event(e).max_powbp_time = max_powbp_time;
                sites(s).condition(c).event(e).max_itpcbp = max_itpcbp;
                sites(s).condition(c).event(e).max_powbp = max_powbp;
                
                % just taking over (and squeeze)

                sites(s).condition(c).event(e).nTriggers = event.observed.ntriggers;
                sites(s).condition(c).event(e).time = event.time;
                sites(s).condition(c).event(e).tfr_time = event.tfr_time;

                sites(s).condition(c).event(e).evoked = squeeze(event.normalized.evoked.mean);
                sites(s).condition(c).event(e).itpc     = squeeze(event.normalized.itpc.mean);
                sites(s).condition(c).event(e).pow      = squeeze(event.normalized.pow.mean);
                sites(s).condition(c).event(e).itpcbp   = squeeze(event.normalized.itpcbp.mean);
                sites(s).condition(c).event(e).powbp    = squeeze(event.normalized.powbp.mean);
                
                sites(s).condition(c).event(e).evoked_R = squeeze(event.observed.evoked.mean);
                sites(s).condition(c).event(e).itpc_R   = squeeze(event.observed.itpc.mean);
                sites(s).condition(c).event(e).pow_R    = squeeze(event.observed.pow.mean);
                sites(s).condition(c).event(e).itpcbp_R = squeeze(event.observed.itpcbp.mean);
                sites(s).condition(c).event(e).powbp_R  = squeeze(event.observed.powbp.mean);
                
                sites(s).condition(c).event(e).evoked_S = squeeze(event.surrogate.evoked.mean);
                sites(s).condition(c).event(e).itpc_S   = squeeze(event.surrogate.itpc.mean);
                sites(s).condition(c).event(e).pow_S    = squeeze(event.surrogate.pow.mean);
                sites(s).condition(c).event(e).itpcbp_S = squeeze(event.surrogate.itpcbp.mean);
                sites(s).condition(c).event(e).powbp_S  = squeeze(event.surrogate.powbp.mean);
                
                sites(s).condition(c).event(e).evoked_sig   = squeeze(event.significance.evoked);
                sites(s).condition(c).event(e).itpc_sig     = squeeze(event.significance.itpc);
                sites(s).condition(c).event(e).pow_sig      = squeeze(event.significance.pow);
                
                sites(s).condition(c).event(e).itpcbp_sig   = squeeze(event.significance.itpcbp);
                sites(s).condition(c).event(e).powbp_sig    = squeeze(event.significance.powbp);
            end
        end
    end

    % now check consistent sites
    conditions_ok=cat(3,sites.conditions_valid);
    incompatible_events=~any(conditions_ok,3);
    keep_site = arrayfun(@(s) all(s.conditions_valid(~incompatible_events)), sites);
    sites = sites(keep_site);

    sites = ecg_bna_population_label_site_targets(sites, cfg);
    save(fileName_sites,'sites','incompatible_events')
    
else
    load(fileName_sites);
    sites = ecg_bna_population_label_site_targets(sites, cfg);
end
targets = unique({sites.target});

%% Computing the Target-wise averaging of total available sites
startfreq = cfg.population.start_freq_hz;
colsbp = jet(length(cfg.lfp.frequency_bands));
fbx=find(cfg.lfp.frequency_bands(:,1)>=startfreq,1,'first');
frequency_bands=cfg.lfp.frequency_bands(fbx:end,:);
colsbp=colsbp(fbx:end,:);
freqb=num2cell(strcat(num2str(round(frequency_bands(:,1))), '-',num2str(round(frequency_bands(:,2))), ' Hz'),2);
fx=find(cfg.lfp.foi>=startfreq,1,'first');
freq = cfg.lfp.foi(fx:end);


if reprocess2
    NaNseparator = 100/25;
    % Panel fields appended along time (dim 2); same names as per-event struct E.
    concat_fields = {'pow', 'itpc', 'evoked', 'itpcbp', 'powbp', ...
        'pow_sig', 'itpc_sig', 'powbp_sig', 'itpcbp_sig', 'evoked_sig', ...
        'pow_popsig', 'itpc_popsig', 'powbp_popsig', 'itpcbp_popsig', 'evoked_popsig', ...
        'errorbars', 'tfr_time', 'evoked_time'};
    evoked_eb = lower(cfg.grand_avg.evoked_errorbars);

    for t = 1:length(targets)
        sites_for_this_target = arrayfun(@(x) any(strfind(x.target, targets{t})), sites);
        target_sites = sites(sites_for_this_target);
        condition = vertcat(target_sites.condition);

        for c = 1:size(condition, 2)
            events = cat(1, condition(:, c).event);
            n_ew = numel(cfg.WINDOWS);

            concat = struct();
            n_freqs = size(events(1, 1).max_itpcbp, 1);
            concat.nTriggers = round(mean(reshape([events.nTriggers], size(events)), 1));
            concat.max_itpcbp = reshape([events.max_itpcbp], [n_freqs, size(events)]);
            concat.max_powbp = reshape([events.max_powbp], [n_freqs, size(events)]);
            concat.max_itpcbp_time = reshape([events.max_itpcbp_time], [n_freqs, size(events)]);
            concat.max_powbp_time = reshape([events.max_powbp_time], [n_freqs, size(events)]);
            for k = 1:numel(concat_fields)
                concat.(concat_fields{k}) = [];
            end

            for e = 1:n_ew
                to_cat = {'evoked', 'pow', 'itpc', 'powbp', 'itpcbp'};
                for n_cat = 1:numel(to_cat)
                    CN = to_cat{n_cat};
                    switch CN
                        case {'pow', 'itpc'}
                            fstart = fx;
                        case {'powbp', 'itpcbp'}
                            fstart = fbx;
                        case 'evoked'
                            fstart = 1;
                    end
                    CAT = cat(3, events(:, e).(CN));
                    CATsigabs = abs(cat(3, events(:, e).([CN '_sig'])));
                    if strcmp(CN, 'evoked')
                        if size(CAT, 1) > 1 && size(CAT, 2) == 1
                            CAT = permute(CAT, [2 1 3]);
                            CATsigabs = permute(CATsigabs, [2 1 3]);
                        end
                        CAT = reshape(CAT, 1, size(CAT, 2), []);
                        CATsigabs = reshape(CATsigabs, 1, size(CATsigabs, 2), []);
                    elseif ndims(CAT) < 3
                        CAT = reshape(CAT, size(CAT, 1), size(CAT, 2), 1);
                        CATsigabs = reshape(CATsigabs, size(CATsigabs, 1), size(CATsigabs, 2), 1);
                    end
                    CAT = CAT(fstart:end, :, :);
                    CATsigabs = CATsigabs(fstart:end, :, :);
                    CATsigsigned = CATsigabs .* sign(CAT);

                    E.(CN) = mean(CAT, 3, 'omitnan');
                    E.([CN '_sig']) = mean(CATsigabs, 3, 'omitnan') * 100;
                    E.([CN '_sig_signed']) = mean(CATsigsigned, 3, 'omitnan') * 100;
                    if size(CAT, 3) >= 2 && any(isfinite(CAT(:)))
                        [E.([CN '_popsig']), ~] = ecg_bna_population_significance_normalized_parametric(CAT);
                    else
                        E.([CN '_popsig']) = nan(size(CAT, 1), size(CAT, 2));
                    end
                    if ismember(CN, {'powbp', 'itpcbp', 'evoked'})
                        E.([CN '_p']) = ecg_bna_population_significant_n_bins(CATsigabs, events(1, e).time);
                    end
                    if ismember(CN, {'powbp', 'itpcbp'})
                        tmp_max = [events(:, e).(['max_' CN])];
                        tmp_time = [events(:, e).(['max_' CN '_time'])];
                        E.(['max_' CN]) = tmp_max(fstart:end, :);
                        E.(['max_' CN '_time']) = tmp_time(fstart:end, :);
                    end
                end

                E.nTriggers = mean([events(:, e).nTriggers], 'omitnan');
                ev3 = cat(3, events(:, e).evoked);
                if size(ev3, 1) > 1 && size(ev3, 2) == 1
                    ev3 = permute(ev3, [2 1 3]);
                end
                ev3 = reshape(ev3, 1, size(ev3, 2), []);
                E.tfr_time = events(1, e).tfr_time;
                E.evoked_time = events(1, e).time;
                eb_std = std(ev3, 0, 3, 'omitnan');
                if strcmp(evoked_eb, 'sterr')
                    E.errorbars = eb_std ./ sqrt(max(sum(isfinite(ev3), 3), 1));
                else
                    E.errorbars = eb_std;
                end

                for k = 1:numel(concat_fields)
                    fn = concat_fields{k};
                    concat.(fn) = ecg_bna_cat_event_dim2(concat.(fn), E.(fn), NaNseparator);
                end

                tar(t).con(c).(cfg.WINDOWS(e).name) = E;
            end
            tar(t).con(c).cond_name = cfg.CONDITIONS(c).name;
            tar(t).con(c).concat = concat;
        end
        tar(t).target = targets{t};
        tar(t).nSitesLoaded = numel(target_sites);
        tar(t).nSites = numel(target_sites);
    end
    save(fileName_targets,'tar')
else
    load(fileName_targets);
end

if plotit
    plot_nan_sep = round(100/25);
    tfr_ylim_spectra = [0.5, numel(freq) + 0.5];
    tfr_label_stp = diff(tfr_ylim_spectra) / 8;
    tfr_style = 'summary';  % Summary_Figures/Fig5: RYB, symmetric pow, log ITPC display
    %% plotting the results:
    cond = {cfg.CONDITIONS.name};
    plot_names={'POW','ITPC','Power_BP','ITPC_BP','LFP_Evoked'};
    sgtitlesettings={'Color', [0 0 0], 'FontSize', 12, 'Interpreter', 'none'};
    
    % Smoothing Kernel here:
    win = 1:cfg.lfp.smoothWin; win=win-(numel(win)+1)/2;
    half_win = ceil(size(win,2)/2)-1;
    gaussian_kernel=normpdf(win,0,numel(win)/6);
    gaussian_kernel=gaussian_kernel/sum(gaussian_kernel);
    
    %% figure 1 - overview
    for t = 1: length(targets)
        if tar(t).nSites == 0
            continue;
        end
        for c = 1:length(cond)
            tfr_time=tar(t).con(c).concat.tfr_time;
            tfr_events=ecg_bna_build_plot_time_events(cfg, tfr_time, plot_nan_sep);
            
            popS = tar(t).con(c).concat;
            powbp   = popS.powbp;
            itpcbp  = popS.itpcbp;
            evoked     = popS.evoked;
            evoked_eb  = popS.errorbars;
            n_bands_bp = size(powbp, 1);
            
            % create figure
            h(c,t) = figure('units','normalized','position',[0 0 1 1]);
            toplot={squeeze(popS.pow),squeeze(popS.itpc)};
            for sp=1:2
                % =========================== Power & ITPC ============================= %
                sph(c,sp)=subplot(3,2,sp);
                ax=sph(c,sp);
                panel = grand_avg_tfr_cdata(sp, toplot{sp});
                ecg_bna_plot_tfr_image_with_gaps(ax, panel);
                set(ax,'YDir','normal');
                hold(ax, 'on');
                if sp == 1
                    ecg_bna_plot_significance_tfr(ax, popS.pow_popsig);
                else
                    ecg_bna_plot_significance_tfr(ax, popS.itpc_popsig);
                end
                ecg_bna_apply_event_time_axis('tfr_frequency',ax, freq, frequency_bands, tfr_events);
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                collim{c,sp} = ecg_bna_tfr_collim(panel);
                ecg_bna_apply_event_time_axis(ax, tfr_events, tfr_ylim_spectra, tfr_label_stp)
            end
            
            %========================== Bandpassed POWER ==================== %
            sp=3;
            sph(c,sp)=subplot(3,2,sp);
            ax=sph(c,sp);
            hold on;
            set(ax,'ColorOrder',colsbp);
            smoothed=smoothit(powbp,half_win,gaussian_kernel);
            plot(squeeze(smoothed)')
            xlabel('Time(s)'); ylabel('Power (\muV^2)');
            legend(freqb,'fontsize',3);
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            [ylm_bp, stp_bp] = ecg_bna_plot_bp_ylim_sig_margin(ax, n_bands_bp);
            ecg_bna_apply_event_time_axis(ax, tfr_events, ylm_bp, stp_bp);
            ecg_bna_plot_significance_bp(ax, popS.powbp_popsig, n_bands_bp, stp_bp);
            
            %========================== Bandpassed ITPC ==================== %
            sp=4;
            sph(c,sp)=subplot(3,2,sp);
            ax=sph(c,sp);
            hold on;
            set(ax,'ColorOrder',colsbp);
            smoothed=smoothit(itpcbp,half_win,gaussian_kernel);
            plot(squeeze(smoothed)')
            xlabel('Time(s)'); ylabel('ITPC');
            legend(freqb,'fontsize',3);
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            [ylm_bp, stp_bp] = ecg_bna_plot_bp_ylim_sig_margin(ax, n_bands_bp);
            ecg_bna_apply_event_time_axis(ax, tfr_events, ylm_bp, stp_bp);
            ecg_bna_plot_significance_bp(ax, popS.itpcbp_popsig, n_bands_bp, stp_bp);
            
            %========================== LFP evoked Potential ==================== %
            sp=5;
            sph(c,sp)=subplot(3,2,sp);
            ax=sph(c,sp);
            hold on;
            lineProps={'color',[0 0 1]};
            ecg_bna_shaded_error_concat(ax, evoked, evoked_eb, tfr_events, lineProps, ...
                'HalfWin', half_win, 'GaussianKernel', gaussian_kernel);
            
            xlabel('Time(s)'); ylabel('LFP (\muV)');
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            ev_ylm = ecg_bna_plot_ylim_sig_margin(get(ax, 'ylim'), 2);
            set(ax, 'ylim', ev_ylm);
            ecg_bna_apply_event_time_axis(ax, tfr_events, ev_ylm, diff(ev_ylm) / 10);
            ecg_bna_plot_significance_evoked(ax, popS.evoked_popsig);
            
            %=================================================================%
            results_file{c} = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-','avg of ',num2str(tar(t).nSites),' of ',num2str(tar(t).nSitesLoaded),' sites ',withunits]);
            sgtitle(h(c,t),[ cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-avg of ',num2str(tar(t).nSites),' of ',num2str(tar(t).nSitesLoaded),' sites ' ,withunits],sgtitlesettings{:})
            
        end
        
        for c = 1:length(cond)
            figure(h(c,t));
            for sp = 1:2
                grand_avg_apply_tfr_colormap(sph(c, sp), sp, collim, tfr_style, true);
            end
            exportgraphics(h(c,t), [results_file{c} '.pdf'], 'ContentType', 'vector');
        end
    end
    clearall
    
    
    %% figure 2: same as figure 1, but separately for each event
    for e=1:numel(cfg.WINDOWS)
        E=cfg.WINDOWS(e).name;
        
        for t = 1: length(targets)
            if tar(t).nSites == 0
                continue;
            end
            for c = 1:length(cond)
                if incompatible_events(c, e)
                    continue
                end
                k=t+(c-1)*length(targets);
                h(c,t) = figure('units','normalized','position',[0 0 1 1]);
                
                tfr_time=tar(t).con(c).(E).tfr_time;
                plot_time_stub(1).tfr_time = tfr_time;
                plot_time_stub(1).event_name = cfg.WINDOWS(e).name;
                tfr_events = ecg_bna_build_plot_time_events(cfg, plot_time_stub, plot_nan_sep);
                
                popS = tar(t).con(c).(E);
                powbp = popS.powbp;
                itpcbp = popS.itpcbp;
                evoked = popS.evoked;
                evoked_eb = popS.errorbars;
                n_bands_bp = size(powbp, 1);
                
                toplot={popS.pow, popS.itpc};
                sigplot={popS.pow_popsig, popS.itpc_popsig};
                for sp=1:2
                    % =========================== Power & ITPC ============================= %
                    sph(c,sp,t)=subplot(3,2,sp);
                    ax=sph(c,sp,t);
                    hold on
                    panel = grand_avg_tfr_cdata(sp, toplot{sp});
                    ecg_bna_plot_tfr_image_with_gaps(ax, panel);
                    set(ax,'YDir','normal');
                    
                    ecg_bna_plot_significance_tfr(ax, sigplot{sp});
                    
                    ecg_bna_apply_event_time_axis('tfr_frequency',ax, freq, frequency_bands, tfr_events);
                    title(plot_names{sp},'fontsize',10,'interpreter','none');
                    collim{k,sp} = ecg_bna_tfr_collim(panel);
                    ecg_bna_apply_event_time_axis(ax, tfr_events, tfr_ylim_spectra, tfr_label_stp)
                end
                
                %========================== Bandpassed POWER ==================== %
                sp=3;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                set(ax,'ColorOrder',colsbp);
                smoothed=smoothit(powbp,half_win,gaussian_kernel);
                plot(squeeze(smoothed)')
                xlabel('Time(s)'); ylabel('Power (\muV^2)');
                legend(freqb,'fontsize',3);
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                [ylm_bp, stp_bp] = ecg_bna_plot_bp_ylim_sig_margin(ax, n_bands_bp);
                ecg_bna_apply_event_time_axis(ax, tfr_events, ylm_bp, stp_bp);
                ecg_bna_plot_significance_bp(ax, popS.powbp_popsig, n_bands_bp, stp_bp);
                
                %========================== Bandpassed ITPC ==================== %
                sp=4;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                set(ax,'ColorOrder',colsbp);
                smoothed=smoothit(itpcbp,half_win,gaussian_kernel);
                plot(squeeze(smoothed)')
                xlabel('Time(s)'); ylabel('ITPC');
                legend(freqb,'fontsize',3);
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                [ylm_bp, stp_bp] = ecg_bna_plot_bp_ylim_sig_margin(ax, n_bands_bp);
                ecg_bna_apply_event_time_axis(ax, tfr_events, ylm_bp, stp_bp);
                ecg_bna_plot_significance_bp(ax, popS.itpcbp_popsig, n_bands_bp, stp_bp);
                
                %========================== LFP evoked Potential ==================== %
                sp=5;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                lineProps={'color',[0 0 1]};
                ecg_bna_shaded_error_concat(ax, evoked, evoked_eb, tfr_events, lineProps, ...
                    'HalfWin', half_win, 'GaussianKernel', gaussian_kernel);
                xlabel('Time(s)'); ylabel('LFP (\muV)');
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                ev_ylm = ecg_bna_plot_ylim_sig_margin(get(ax, 'ylim'), 2);
                set(ax, 'ylim', ev_ylm);
                ecg_bna_apply_event_time_axis(ax, tfr_events, ev_ylm, diff(ev_ylm) / 10);
                ecg_bna_plot_significance_evoked(ax, popS.evoked_popsig);
                
                %             % format spectra colors
                %             cbtitle = {'(P - \mu) / std','P - \mu'};
                %             for sp=1:2
                %                 subplot(3,2,sp);
                %                 cm = colormap('jet');
                %                 cb = colorbar;
                %                 set(cb,'position',get(cb,'position')+[0.05 0 0 0]);
                %                 set(get(cb,'title'),'string', cbtitle{sp}, 'fontsize',8);
                %                 colormap(cm);
                %             end
                
                results_file{c,t} = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-','avg of ',num2str(tar(t).nSites),' sites ',withunits]);
                sgtitle(h(c,t),[ cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-avg of ',num2str(tar(t).nSites),' sites ' ,withunits],sgtitlesettings{:})
                
            end
            
        end
        
        for c = 1:numel(cond)
            for t=1:length(targets)
                if incompatible_events(c, e)
                    continue
                end
                k=[t:length(targets):numel(cond)*numel(targets)]; %same scaling for conditions within target
                figure(h(c,t));
                for sp = 1:2
                    grand_avg_apply_tfr_colormap(sph(c, sp, t), sp, collim(k, :), tfr_style, true);
                end
                exportgraphics(h(c,t), [results_file{c,t} '.pdf'], 'ContentType', 'vector');
            end
        end
    end
    clearall
    
    %% figure 2.2: all power together
    for e=1:numel(cfg.WINDOWS)
        E=cfg.WINDOWS(e).name;
        
        h(e) = figure('units','normalized','position',[0 0 1 1]);
        k=0;
        for t = 1: length(targets)
            for c = 1:length(cond)
                if tar(t).nSites == 0
                    continue;
                end
                if incompatible_events(c, e)
                    continue
                end
                k=k+1;
                
                tfr_time=tar(t).con(c).(E).tfr_time;
                plot_time_stub(1).tfr_time = tfr_time;
                plot_time_stub(1).event_name = cfg.WINDOWS(e).name;
                tfr_events = ecg_bna_build_plot_time_events(cfg, plot_time_stub, plot_nan_sep);
                
                powbp=tar(t).con(c).(E).powbp;
                itpcbp=tar(t).con(c).(E).itpcbp;
                
                toplot={tar(t).con(c).(E).pow,tar(t).con(c).(E).itpc};
                sigplot={tar(t).con(c).(E).pow_popsig,tar(t).con(c).(E).itpc_popsig};
                sp=1;
                % =========================== Power & ITPC ============================= %
                sph(c,sp,t)=subplot(length(targets),length(cond),k);
                ax=sph(c,sp,t);
                hold on
                panel = grand_avg_tfr_cdata(sp, toplot{sp});
                ecg_bna_plot_tfr_image_with_gaps(ax, panel);
                set(ax,'YDir','normal');
                
                ecg_bna_plot_significance_tfr(ax, sigplot{sp});
                
                ecg_bna_apply_event_time_axis('tfr_frequency',ax, freq, frequency_bands, tfr_events);
                title([targets{t},'-',tar(t).con(c).cond_name '-' num2str(tar(t).nSites) 'sites'],'fontsize',10,'interpreter','none');
                collim{k,sp} = ecg_bna_tfr_collim(panel);
                ecg_bna_apply_event_time_axis(ax, tfr_events, tfr_ylim_spectra, tfr_label_stp)
                
            end
            
        end
        
        for t=1:length(targets)
            for c = 1:length(cond)
                if tar(t).nSites == 0 || incompatible_events(c, e)
                    continue
                end
                k_same_target = t:length(targets):numel(cond) * length(targets);
                grand_avg_apply_tfr_colormap(sph(c, 1, t), 1, collim(k_same_target, :), tfr_style, true);
            end
        end
        
        results_file = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',E,'-power,' withunits]);
        sgtitle(h(e),[ cfg.monkey,'-',E,'-power,' withunits],sgtitlesettings{:})
        exportgraphics(h(e), [results_file '.pdf'], 'ContentType', 'vector');
    end
    
    %% figure 2.3: all itpc together
    for e=1:numel(cfg.WINDOWS)
        E=cfg.WINDOWS(e).name;
        
        h(e) = figure('units','normalized','position',[0 0 1 1]);
        k=0;
        for t = 1: length(targets)
            for c = 1:length(cond)
                if tar(t).nSites == 0
                    continue;
                end
                if incompatible_events(c, e)
                    continue
                end
                k=k+1;
                
                tfr_time=tar(t).con(c).(E).tfr_time;
                plot_time_stub(1).tfr_time = tfr_time;
                plot_time_stub(1).event_name = cfg.WINDOWS(e).name;
                tfr_events = ecg_bna_build_plot_time_events(cfg, plot_time_stub, plot_nan_sep);
                
                powbp=tar(t).con(c).(E).powbp;
                itpcbp=tar(t).con(c).(E).itpcbp;
                
                toplot={tar(t).con(c).(E).pow,tar(t).con(c).(E).itpc};
                sigplot={tar(t).con(c).(E).pow_popsig,tar(t).con(c).(E).itpc_popsig};
                sp=2;
                % =========================== Power & ITPC ============================= %
                sph(c,sp,t)=subplot(length(targets),length(cond),k);
                ax=sph(c,sp,t);
                hold on
                panel = grand_avg_tfr_cdata(sp, toplot{sp});
                ecg_bna_plot_tfr_image_with_gaps(ax, panel);
                set(ax,'YDir','normal');
                
                ecg_bna_plot_significance_tfr(ax, sigplot{sp});
                
                ecg_bna_apply_event_time_axis('tfr_frequency',ax, freq, frequency_bands, tfr_events);
                title([targets{t},'-',tar(t).con(c).cond_name '-' num2str(tar(t).nSites) 'sites'],'fontsize',10,'interpreter','none');
                collim{k,sp} = ecg_bna_tfr_collim(panel);
                ecg_bna_apply_event_time_axis(ax, tfr_events, tfr_ylim_spectra, tfr_label_stp)
                
            end
            
        end
        
        for t=1:length(targets)
            for c = 1:length(cond)
                if tar(t).nSites == 0 || incompatible_events(c, e)
                    continue
                end
                k_same_target = t:length(targets):numel(cond) * length(targets);
                grand_avg_apply_tfr_colormap(sph(c, 2, t), 2, collim(k_same_target, :), tfr_style, true);
            end
        end
        
        results_file = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',E,'-itpc,' withunits]);
        sgtitle(h(e),[ cfg.monkey,'-',E,'-itpc,' withunits],sgtitlesettings{:})
        exportgraphics(h(e), [results_file '.pdf'], 'ContentType', 'vector');
    end
    
    
    clearall
    clear results_file
    
    %% same as figure 2, but now for significances
    for e=1:numel(cfg.WINDOWS)
        E=cfg.WINDOWS(e).name;
        
        for t = 1: length(targets)
            for c = 1:length(cond)
                if incompatible_events(c, e)
                    continue
                end
                k=t+(c-1)*length(targets);
                
                % create figure
                h(c,t) = figure('units','normalized','position',[0 0 1 1]);
                if tar(t).nSites == 0
                    continue;
                end
                
                tfr_time=tar(t).con(c).(E).tfr_time;
                plot_time_stub(1).tfr_time = tfr_time;
                plot_time_stub(1).event_name = E;
                tfr_events = ecg_bna_build_plot_time_events(cfg, plot_time_stub, plot_nan_sep);
                powbp=tar(t).con(c).(E).powbp_sig;
                itpcbp=tar(t).con(c).(E).itpcbp_sig;
                evoked=tar(t).con(c).(E).evoked_sig;
                
                % =========================== Power & ITPC ============================= %
                toplot={tar(t).con(c).(E).pow_sig,tar(t).con(c).(E).itpc_sig};
                for sp=1:2
                    sph(c,sp,t)=subplot(3,2,sp);
                    ax=sph(c,sp,t);
                    hold on
                    ecg_bna_plot_tfr_image_with_gaps(ax, toplot{sp});
                    set(ax,'YDir','normal');
                    ecg_bna_apply_event_time_axis('tfr_frequency',ax, freq, frequency_bands, tfr_events);
                    title(plot_names{sp},'fontsize',10,'interpreter','none');
                    collim{k,sp} = ecg_bna_tfr_collim(toplot{sp});
                    ecg_bna_apply_event_time_axis(ax, tfr_events, tfr_ylim_spectra, tfr_label_stp)
                end
                
                %========================== Bandpassed POWER ==================== %
                sp=3;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                set(ax,'ColorOrder',colsbp);
                smoothed=smoothit(powbp,half_win,gaussian_kernel);
                plot(squeeze(smoothed)')
                xlabel('Time(s)'); ylabel('sig. Power [% of sites]');
                legend(freqb,'fontsize',3);
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
                
                %========================== Bandpassed ITPC ==================== %
                sp=4;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                set(ax,'ColorOrder',colsbp);
                smoothed=smoothit(itpcbp,half_win,gaussian_kernel);
                plot(squeeze(smoothed)')
                xlabel('Time(s)'); ylabel('sig. ITPC [% of sites]');
                legend(freqb,'fontsize',3);
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
                
                %========================== LFP evoked Potential ==================== %
                sp=5;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                smoothed_mean=smoothit(evoked,half_win,gaussian_kernel);
                plot(1:numel(smoothed_mean),smoothed_mean,'color',[0 0 1]);
                xlabel('Time(s)'); ylabel('sig. LFP [% of sites]');
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
                
                % format spectra colors
                cbtitle = {'% sig','% sig'};
                for sp=1:2
                    subplot(3,2,sp);
                    cm = colormap('jet');
                    cb = colorbar;
                    set(cb,'position',get(cb,'position')+[0.05 0 0 0]);
                    set(get(cb,'title'),'string', cbtitle{sp}, 'fontsize',8);
                    colormap(cm);
                end
                
                results_file{c,t} = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-','sig% of ',num2str(tar(t).nSites),' sites ',withunits]);
                sgtitle(h(c,t),[cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-sig% of ',num2str(tar(t).nSites),' sites ' ,withunits],sgtitlesettings{:})
            end
        end
        
        for c = 1:length(cond)
            for t=1:length(targets)
                if incompatible_events(c, e)
                    continue
                end
                figure(h(c,t));
                for sp=1:2
                    subplot(sph(c,sp,t));
                    set(gca,'CLim',[min([collim{:,sp}]) max([collim{:,sp}])]);
                end
                exportgraphics(h(c,t), [results_file{c,t} '.pdf'], 'ContentType', 'vector');
            end
        end
    end
    
    clear results_file
    clearall
    
    for e=1:numel(cfg.WINDOWS)
        E=cfg.WINDOWS(e).name;
        h(e) = figure('units','normalized','position',[0 0 1 1]);

        t_ok = find([tar.nSites] > 0, 1, 'first');
        if isempty(t_ok)
            continue
        end
        tfr_time = tar(t_ok).con(1).(E).tfr_time;
        plot_time_stub(1).tfr_time = tfr_time;
        plot_time_stub(1).event_name = cfg.WINDOWS(e).name;
        tfr_events = ecg_bna_build_plot_time_events(cfg, plot_time_stub, plot_nan_sep);
        k = 0;
        for t = 1: length(targets)
            if tar(t).nSites == 0
                continue
            end
            for c = 1:length(cond)
                if incompatible_events(c, e)
                    continue
                end
                k = k + 1;
                evoked=tar(t).con(c).(E).evoked_sig;
                pval=tar(t).con(c).(E).evoked_p(1);
                if pval<0.001
                    ptoplot='<0.001';
                else
                    ptoplot=num2str(round(pval*1000)/1000);
                end
                %========================== LFP evoked Potential ==================== %
                sp=5;
                sph(c,sp,t)=subplot(length(targets), length(cond), k);
                ax=sph(c,sp,t);
                hold on;
                smoothed_mean=smoothit(evoked,half_win,gaussian_kernel);
                plot(1:numel(smoothed_mean),smoothed_mean,'color',[0 0 1]);
                xlabel('Time(s)'); ylabel('sig. LFP [% of sites]');
                title([targets{t} '-' cond{c} '-' num2str(tar(t).nSites) 'sites-p=' ptoplot],'fontsize',10,'interpreter','none');
                
                ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
                
            end
        end       %sgtitle(h(c,t),[cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-sig% of ',num2str(tar(t).nSites),' sites ' ,withunits],sgtitlesettings{:})
        
        results_file = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',E,'-','sig% of evoked, ',withunits]);
        
        exportgraphics(h(e), [results_file '.pdf'], 'ContentType', 'vector');
        %     for c = 1:length(cond)
        %         for t=1:length(targets)
        %             figure(h(c,t));
        %             for sp=1:2
        %                 subplot(sph(c,sp,t));
        %                 set(gca,'CLim',[min([collim{:,sp}]) max([collim{:,sp}])]);
        %             end
        %
        %         end
        %     end
    end
    
    clear results_file
    clearall
    
    
    
    for e=1:numel(cfg.WINDOWS)
        E=cfg.WINDOWS(e).name;
        
        for t = 1: length(targets)
            for c = 1:length(cond)
                if incompatible_events(c, e)
                    continue
                end
                k=t+(c-1)*length(targets);
                
                % create figure
                h(c,t) = figure('units','normalized','position',[0 0 1 1]);
                if tar(t).nSites == 0
                    continue;
                end
                
                tfr_time=tar(t).con(c).(E).tfr_time;
                plot_time_stub(1).tfr_time = tfr_time;
                plot_time_stub(1).event_name = E;
                tfr_events = ecg_bna_build_plot_time_events(cfg, plot_time_stub, plot_nan_sep);
                powbp=tar(t).con(c).(E).powbp_sig;
                itpcbp=tar(t).con(c).(E).itpcbp_sig;
                evoked=tar(t).con(c).(E).evoked_sig;
                
                % =========================== Power & ITPC ============================= %
                toplot={tar(t).con(c).(E).pow_sig,tar(t).con(c).(E).itpc_sig};
                for sp=1:2
                    sph(c,sp,t)=subplot(3,2,sp);
                    ax=sph(c,sp,t);
                    hold on
                    ecg_bna_plot_tfr_image_with_gaps(ax, toplot{sp});
                    set(ax,'YDir','normal');
                    ecg_bna_apply_event_time_axis('tfr_frequency',ax, freq, frequency_bands, tfr_events);
                    title(plot_names{sp},'fontsize',10,'interpreter','none');
                    collim{k,sp} = ecg_bna_tfr_collim(toplot{sp});
                    ecg_bna_apply_event_time_axis(ax, tfr_events, tfr_ylim_spectra, tfr_label_stp)
                end
                
                %========================== Bandpassed POWER ==================== %
                sp=3;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                set(ax,'ColorOrder',colsbp);
                smoothed=smoothit(powbp,half_win,gaussian_kernel);
                plot(squeeze(smoothed)')
                xlabel('Time(s)'); ylabel('sig. Power [% of sites]');
                legend(freqb,'fontsize',3);
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
                
                %========================== Bandpassed ITPC ==================== %
                sp=4;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                set(ax,'ColorOrder',colsbp);
                smoothed=smoothit(itpcbp,half_win,gaussian_kernel);
                plot(squeeze(smoothed)')
                xlabel('Time(s)'); ylabel('sig. ITPC [% of sites]');
                legend(freqb,'fontsize',3);
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
                
                %========================== LFP evoked Potential ==================== %
                sp=5;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                smoothed_mean=smoothit(evoked,half_win,gaussian_kernel);
                plot(1:numel(smoothed_mean),smoothed_mean,'color',[0 0 1]);
                xlabel('Time(s)'); ylabel('sig. LFP [% of sites]');
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
                
                % format spectra colors
                cbtitle = {'% sig','% sig'};
                for sp=1:2
                    subplot(3,2,sp);
                    cm = colormap('jet');
                    cb = colorbar;
                    set(cb,'position',get(cb,'position')+[0.05 0 0 0]);
                    set(get(cb,'title'),'string', cbtitle{sp}, 'fontsize',8);
                    colormap(cm);
                end
                
                results_file{c,t} = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-','sig% of ',num2str(tar(t).nSites),' sites ',withunits]);
                sgtitle(h(c,t),[cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-sig% of ',num2str(tar(t).nSites),' sites ' ,withunits],sgtitlesettings{:})
            end
        end
        
        for c = 1:length(cond)
            for t=1:length(targets)
                if incompatible_events(c, e)
                    continue
                end
                figure(h(c,t));
                for sp=1:2
                    subplot(sph(c,sp,t));
                    set(gca,'CLim',[min([collim{:,sp}]) max([collim{:,sp}])]);
                end
                exportgraphics(h(c,t), [results_file{c,t} '.pdf'], 'ContentType', 'vector');
            end
        end
    end
    
    clear results_file
    clearall
    
    %% same as figure 2, but now for SIGNED significances
    for e=1:numel(cfg.WINDOWS)
        E=cfg.WINDOWS(e).name;
        for t = 1: length(targets)
            for c = 1:length(cond)
                if incompatible_events(c, e)
                    continue
                end
                k=t+(c-1)*length(targets);
                nsites=[' of ',num2str(size(tar(t).con(c).concat.max_itpcbp,2)),' sites,'];
                ntriggers=[num2str(tar(t).con(c).concat.nTriggers),' avg nTriggers'];
                ncond=['-' strrep(cond{c},'_',' ') '-'];
                
                % create figure
                h(c,t) = figure('units','normalized','position',[0 0 1 1]);
                if tar(t).nSites == 0
                    continue;
                end
                
                tfr_time=tar(t).con(c).(E).tfr_time;
                plot_time_stub(1).tfr_time = tfr_time;
                plot_time_stub(1).event_name = E;
                tfr_events = ecg_bna_build_plot_time_events(cfg, plot_time_stub, plot_nan_sep);
                powbp=tar(t).con(c).(E).powbp_sig_signed;
                itpcbp=tar(t).con(c).(E).itpcbp_sig_signed;
                evoked=tar(t).con(c).(E).evoked_sig_signed;
                
                % =========================== Power & ITPC ============================= %
                toplot={tar(t).con(c).(E).pow_sig_signed,tar(t).con(c).(E).itpc_sig_signed};
                for sp=1:2
                    sph(c,sp,t)=subplot(3,2,sp);
                    ax=sph(c,sp,t);
                    hold on
                    ecg_bna_plot_tfr_image_with_gaps(ax, toplot{sp});
                    set(ax,'YDir','normal');
                    
                    ecg_bna_apply_event_time_axis('tfr_frequency',ax, freq, frequency_bands, tfr_events);
                    title(plot_names{sp},'fontsize',10,'interpreter','none');
                    collim{k,sp} = ecg_bna_tfr_collim(toplot{sp});
                    ecg_bna_apply_event_time_axis(ax, tfr_events, tfr_ylim_spectra, tfr_label_stp)
                end
                
                %========================== Bandpassed POWER ==================== %
                sp=3;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                set(ax,'ColorOrder',colsbp);
                smoothed=smoothit(powbp,half_win,gaussian_kernel);
                plot(squeeze(smoothed)')
                xlabel('Time(s)'); ylabel('sig. Power [% of sites]');
                legend(freqb,'fontsize',3);
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
                
                %========================== Bandpassed ITPC ==================== %
                sp=4;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                set(ax,'ColorOrder',colsbp);
                smoothed=smoothit(itpcbp,half_win,gaussian_kernel);
                plot(squeeze(smoothed)')
                xlabel('Time(s)'); ylabel('sig. ITPC [% of sites]');
                legend(freqb,'fontsize',3);
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
                
                %========================== LFP evoked Potential ==================== %
                sp=5;
                sph(c,sp,t)=subplot(3,2,sp);
                ax=sph(c,sp,t);
                hold on;
                smoothed_mean=smoothit(evoked,half_win,gaussian_kernel);
                plot(1:numel(smoothed_mean),smoothed_mean,'color',[0 0 1]);
                xlabel('Time(s)'); ylabel('sig. LFP [% of sites]');
                title(plot_names{sp},'fontsize',10,'interpreter','none');
                ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
                
                %% format spectra colors
                cbtitle = {'% sig','% sig'};
                for sp=1:2
                    subplot(3,2,sp);
                    cm = colormap('jet');
                    cb = colorbar;
                    set(cb,'position',get(cb,'position')+[0.05 0 0 0]);
                    set(get(cb,'title'),'string', cbtitle{sp}, 'fontsize',8);
                    colormap(cm);
                end
                
                results_file{c,t} = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',targets{t},ncond,E,'-','signed sig%',nsites,withunits]);
                sgtitle(h(c,t),[ cfg.monkey,'-',targets{t},ncond,E,'- (signed) sig%',nsites,withunits],sgtitlesettings{:})
            end
        end
        
        for c = 1:length(cond)
            for t=1:length(targets)
                if incompatible_events(c, e)
                    continue
                end
                figure(h(c,t));
                for sp=1:2
                    subplot(sph(c,sp,t));
                    set(gca,'CLim',[min([collim{:,sp}]) max([collim{:,sp}])]);
                end
                exportgraphics(h(c,t), [results_file{c,t} '.pdf'], 'ContentType', 'vector');
            end
        end
    end
    
    clear results_file
    clearall
    
    %% plotting max values versus time of max for ITPC/POW:
    for e=1:numel(cfg.WINDOWS)
        E=cfg.WINDOWS(e).name;
        for t = 1:length(targets)
            if tar(t).nSites == 0
                continue;
            end
            h = figure('Name',['Max ITPCbp/POWbp in ' E ' of Target=' tar(t).target],'NumberTitle','off');
            for c = 1:length(cond)
                if incompatible_events(c, e)
                    continue
                end
                hItpc = [];
                labItpc = {};
                hPow = [];
                labPow = {};
                for fb = 1: length(freqb)
                    % itpcbp
                    subplot(length(cond),2,2*c-1)
                    hold on
                    tIt = tar(t).con(c).(E).max_itpcbp_time(fb,:);
                    vIt = tar(t).con(c).(E).max_itpcbp(fb,:);
                    useIt = isfinite(tIt) & isfinite(vIt);
                    if any(useIt)
                        hItpc(end+1) = scatter(tIt(useIt), vIt(useIt), 15, colsbp(fb,:)); %#ok<SAGROW>
                        labItpc{end+1} = freqb{fb}; %#ok<SAGROW>
                    end
                    title([' max itpc-bp in ', strrep(cond{c},'_',' '),' for ',num2str(tar(t).nSites),...
                        ' sites,',num2str(tar(t).con(c).(E).nTriggers),' avg nTriggers'],'FontSize',6,'Interpreter','latex');
                    xlabel('time (s)','Interpreter','latex'), ylabel('Max ITPC value','Interpreter','latex');
                    
                    % powbp
                    subplot(length(cond),2,2*c)
                    hold on
                    tPw = tar(t).con(c).(E).max_powbp_time(fb,:);
                    vPw = tar(t).con(c).(E).max_powbp(fb,:);
                    usePw = isfinite(tPw) & isfinite(vPw);
                    if any(usePw)
                        hPow(end+1) = scatter(tPw(usePw), vPw(usePw), 15, colsbp(fb,:)); %#ok<SAGROW>
                        labPow{end+1} = freqb{fb}; %#ok<SAGROW>
                    end
                    title([' max power-bp in ', strrep(cond{c},'_',' '),' for ',num2str(tar(t).nSites),...
                        ' sites,',num2str(tar(t).con(c).concat.nTriggers),' avg nTriggers'],'FontSize',6,'Interpreter','latex');
                    xlabel('time (s)','Interpreter','latex'), ylabel('Max POWER value','Interpreter','latex');
                    
                end
                
                subplot(length(cond),2,2*c-1)
                plot([0,0],get(gca,'ylim'),'k--','HandleVisibility','off')
                if ~isempty(hItpc)
                    legend(hItpc, labItpc, 'FontSize', 5)
                    legend('boxoff')
                end
                
                subplot(length(cond),2,2*c)
                plot([0,0],get(gca,'ylim'),'k--','HandleVisibility','off')
                if ~isempty(hPow)
                    legend(hPow, labPow, 'FontSize', 5)
                    legend('boxoff')
                end
                
            end
            sgtitle([strrep(tar(t).target,'_','-') '-' E],sgtitlesettings{:});
            results_file = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',targets{t},'-',E,'-Max_ITPCbp_POWbp_of ',num2str(tar(t).nSites),' sites ', withunits]);
            exportgraphics(h, [results_file '.pdf'], 'ContentType', 'vector');
        end
        close all,
        clc
    end
    clear results_file
    clearall
    
    %% plotting the avgogram of the timing of the Max ITPC/POW:
    for e=1:numel(cfg.WINDOWS)
        E=cfg.WINDOWS(e).name;
        t_ref = [];
        for ti = 1:length(targets)
            if tar(ti).nSites == 0
                continue
            end
            for ci = 1:length(cond)
                if incompatible_events(ci, e)
                    continue
                end
                t_ref = tar(ti).con(ci).(E).tfr_time(:)';
                break
            end
            if ~isempty(t_ref)
                break
            end
        end
        if numel(t_ref) < 2
            continue;
        end
        dt = median(diff(t_ref(isfinite(t_ref))));
        if ~isfinite(dt) || dt <= 0
            continue;
        end
        bins = t_ref(1):10 * dt:t_ref(end);
        for t = 1:length(targets)
            if tar(t).nSites == 0
                continue;
            end
            h = figure('Name',['Max ITPCbp/POWbp in ' E ' of Target=' tar(t).target],'NumberTitle','off');
            sp1 = gobjects(length(cond), 1);
            sp2 = gobjects(length(cond), 1);
            for c = 1:length(cond)
                if incompatible_events(c, e)
                    continue
                end
                ncond=strrep(cond{c},'_',' ');
                ntriggers=[num2str(tar(t).con(c).(E).nTriggers),' avg nTriggers'];
                ns=size(tar(t).con(c).(E).max_itpcbp_time,2);
                nsites=[' of ',num2str(ns),' sites,'];
                for fb = 1: length(freqb)
                    % itpcbp
                    sp1(c)=subplot(length(cond),2,2*c-1);
                    
                    [nelements,centers]= hist(squeeze(tar(t).con(c).(E).max_itpcbp_time(fb,:)),bins);
                    nelements=nelements/ns;
                    plot(centers,nelements,'-','Color',colsbp(fb,:));
                    hold on
                    title([' max itpc-bp in ',E,' ',ncond,nsites,ntriggers],'FontSize',6,'Interpreter','latex');
                    xlabel('Max ITPC times','Interpreter','latex');
                    set(gca,'xlim',[bins(1) bins(end)])
                    
                    % powbp
                    sp2(c)=subplot(length(cond),2,2*c);
                    [nelements,centers]= hist(squeeze(tar(t).con(c).(E).max_powbp_time(fb,:)),bins);
                    nelements=nelements/ns;
                    plot(centers,nelements,'-','Color',colsbp(fb,:));
                    hold on
                    title([' max power-bp in ',E,' ',ncond,nsites,ntriggers],'FontSize',6,'Interpreter','latex');
                    xlabel('Max POWER times','Interpreter','latex');
                    set(gca,'xlim',[bins(1) bins(end)])
                end
            end
            ok1 = isgraphics(sp1);
            ok2 = isgraphics(sp2);
            if ~any(ok1)
                close(h);
                continue;
            end
            legend(freqb,'FontSize',5)
            legend('boxoff')
            ylims1 = reshape(get(sp1(ok1), 'ylim'), [], 2);
            ymax1 = max([ylims1{:, 2}]);
            set(sp1(ok1), 'ylim', [0 ymax1]);
            ylims2 = reshape(get(sp2(ok2), 'ylim'), [], 2);
            ymax2 = max([ylims2{:, 2}]);
            set(sp2(ok2), 'ylim', [0 ymax2]);
            for c = 1:length(cond)
                if ~ok1(c)
                    continue
                end
                plot(sp1(c), [0, 0], get(sp1(c), 'ylim'), 'k--', 'HandleVisibility', 'off')
                plot(sp2(c), [0, 0], get(sp2(c), 'ylim'), 'k--', 'HandleVisibility', 'off')
            end
            
            sgtitle([strrep(tar(t).target,'_','-') '-' E],sgtitlesettings{:});
            results_file = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',targets{t},'-',E,'-Time_of_Max_ITPCbp_POWbp ',num2str(tar(t).nSites),' sites ', withunits]);
            exportgraphics(h, [results_file '.pdf'], 'ContentType', 'vector');
        end
        close all,
        clc
    end
    clear results_file
    clearall
    
    % %% plotting the avgogram of the timing of the Max ITPC/POW:
    % bins=cfg.analyse_states{1,4}:cfg.lfp.timestep*10:cfg.analyse_states{1,5};
    % for t = 1: length(targets)
    %     if tar(t).nSites == 0
    %         continue;
    %     end
    %     h = figure;
    %     for c = 1:length(cond)
    %         nsites=[' for ',num2str(size(tar(t).con(c).concat.max_itpcbp,2)),' sites,'];
    %         ntriggers=[num2str(tar(t).con(c).concat.nTriggers),' avg nTriggers'];
    %         ncond=strrep(cond{c},'_',' ');
    %         for fb = 1: length(freqb)
    %
    %             % itpcbp
    %             sp1=subplot(2,2,2*c-1);
    %             [nelements,centers]= hist(squeeze(tar(t).con(c).concat.max_itpcbp_time(fb,:)),bins);
    %             plot(centers,nelements,'-','Color',colsbp(fb,:));
    %             hold on
    %             title([' max itpc-bp in ',ncond,nsites,ntriggers],'FontSize',6,'Interpreter','latex');
    %             xlabel('Max ITPC times','Interpreter','latex');
    %             set(gca,'xlim',[-0.25,0.25])
    %
    %             % powbp
    %             sp2=subplot(2,2,2*c);
    %             [nelements,centers]= hist(squeeze(tar(t).con(c).concat.max_powbp_time(fb,:)),bins);
    %             plot(centers,nelements,'-','Color',colsbp(fb,:));
    %             hold on
    %             title([' max power-bp in ',ncond,nsites,ntriggers],'FontSize',6,'Interpreter','latex');
    %             xlabel('Max POWER times','Interpreter','latex');
    %             set(gca,'xlim',[-0.25,0.25])
    %         end
    %         legend(freqb,'FontSize',5)
    %         legend('boxoff')
    %         plot(sp1,[0,0],get(sp1,'ylim'),'k--')
    %         plot(sp2,[0,0],get(sp2,'ylim'),'k--')
    %     end
    %     sgtitle(['Target=',strrep(tar(t).target,'_','-')],sgtitlesettings{:});
    %     results_file = fullfile(cfg.fldr.LFP_root, [cfg.monkey,'-',targets{t},'-','Time_of_Max_ITPCbp_POWbp',nsites,withunits]);
    %     exportgraphics(h, [results_file '.pdf'], 'ContentType', 'vector');
    % end
    % clearall
    %
end

end

function panel = grand_avg_tfr_cdata(sp, data)
% Log-display ITPC for population TFR (Fig5); pow unchanged.
panel = data;
if sp == 2
    panel = ecg_bna_tfr_itpc_log_display(panel);
end
end

function grand_avg_apply_tfr_colormap(ax, sp, collim_sel, style, with_colorbar)
measure = {'pow', 'itpc'};
cb_title = {'n. Pow', 'n. ITPC'};
clim = ecg_bna_tfr_clim_aggregate(measure{sp}, collim_sel(:, sp), 'Style', style);
opts = {'Style', style, 'Colorbar', with_colorbar};
if with_colorbar
    opts = [opts, {'ColorbarTitle', cb_title{sp}}]; %#ok<AGROW>
    if sp == 2
        opts = [opts, {'ItpcColorbarTicks', true}]; %#ok<AGROW>
    end
end
opts = [opts, {'PlotMethod', 'normalized'}]; %#ok<AGROW>
ecg_bna_apply_tfr_colormap(ax, measure{sp}, clim, opts{:});
end

function clearall
close all,
clear results_file sph h collim
clc
end

function out=smoothit(in,half_win,gaussian_kernel)
jnk=[];
concat_input = cat(2,(in(:,half_win:-1:1)),in);
concat_input = cat(2,concat_input, (in(:,end:-1:end-half_win+1)));
for k=1:size(concat_input,1)
    jnk(k,:)= conv(squeeze(concat_input(k,:)),gaussian_kernel,'same');
end
out = jnk(:,half_win+1:end-half_win);
end


