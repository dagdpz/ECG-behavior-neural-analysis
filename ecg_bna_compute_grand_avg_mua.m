function tar = ecg_bna_compute_grand_avg_mua(cfg,withunits)

reprocess = cfg.grand_avg.reprocess_sites;
reprocess2 = cfg.grand_avg.reprocess_targets;
fileName = fullfile([cfg.fldr.MUA_root filesep 'Grand_avg_mua_sites_',withunits,'.mat']);
fileName2 = fullfile([cfg.fldr.MUA_root filesep 'Grand_avg_mua_targets_',withunits,'.mat']);

if reprocess
    data_path = cfg.fldr.MUA_sites;
    all_mua_data = dir(fullfile(data_path, '*.mat'));
    % storing all the Triggered parameters of the sites in the results folder:
    sites = struct;
    s=0;
    for f = 1:length(all_mua_data)
        load(fullfile(data_path, all_mua_data(f).name))
        session = triggered_site_data.session;
        site_ID = triggered_site_data.site_ID;
        if isfield(cfg, 'monkey') && ~isempty(cfg.monkey)
            prefix = cfg.monkey(1:min(3, numel(cfg.monkey)));
            if ~contains(site_ID, prefix, 'IgnoreCase', true)
                continue;
            end
        end
        switch withunits
            case 'Cue_responsive'
                if ~ismember(site_ID,cfg.site_IDS)
                    continue
                end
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
        sites(s).n_conditions_ok = sum(any(triggered_site_data.conditions_valid, 2));
        sites(s).conditions_valid = triggered_site_data.conditions_valid;
        sites(s).site_ID = site_ID;
        sites(s).target = triggered_site_data.target;
        if isfield(triggered_site_data, 'hemisphere')
            sites(s).hemisphere = triggered_site_data.hemisphere;
        end
        
        for c = 1:length(triggered_site_data.condition)
            con=triggered_site_data.condition(c);
            sites(s).condition(c).condition_name = con.label;
            for e = 1:numel(cfg.WINDOWS)
                if numel(con.event) < e
                    continue;
                end
                event = con.event(e);

                nTriggers = event.observed.ntriggers;
                time      = event.time;
                evoked_time  = event.tfr_time;
                evoked       = squeeze(event.normalized.evoked.mean);
                evoked_observed       = squeeze(event.observed.evoked.mean);
                evoked_observed_std       = squeeze(event.observed.evoked.std);
                evoked_surrogate       = squeeze(event.surrogate.evoked.mean);
                evoked_surrogate_std       = squeeze(event.surrogate.evoked.std);
                
%                 p=event.prevspost.p;
%                 h=event.prevspost.h;
                
                evoked_sig     =squeeze(abs(event.significance.evoked));
                                
                sites(s).condition(c).event(e).nTriggers = nTriggers;
                sites(s).condition(c).event(e).evoked = evoked;               
                sites(s).condition(c).event(e).evoked_sig = evoked_sig;                  
                v_sig = evoked_sig(:);
                sites(s).condition(c).event(e).any_sig = any(v_sig(isfinite(v_sig)));
                sites(s).condition(c).event(e).evoked_observed = evoked_observed;               
                sites(s).condition(c).event(e).evoked_observed_std = evoked_observed_std;               
                sites(s).condition(c).event(e).evoked_surrogate = evoked_surrogate;               
                sites(s).condition(c).event(e).evoked_surrogate_std = evoked_surrogate_std;        
%                 sites(s).condition(c).event(e).p = p;       
%                 sites(s).condition(c).event(e).h = h;                      
                
                sites(s).condition(c).event(e).time = time;
                sites(s).condition(c).event(e).tfr_time = evoked_time;
                
                %% some comparison of before and after trigger
            end
        end
    end
    
    if s == 0
        sites = struct([]);
        incompatible_events = true(1, numel(cfg.WINDOWS));
    else
        sites = sites([sites.n_conditions_ok] > 0);
        conditions_ok = cat(3, sites.conditions_valid);
        incompatible_events = ~any(conditions_ok, 3);
        keep_site = arrayfun(@(x) all(x.conditions_valid(~incompatible_events)), sites);
        sites = sites(keep_site);
    end
    sites = ecg_bna_population_label_site_targets(sites, cfg);
    save(fileName, 'sites', 'incompatible_events');
    
else
    load(fileName);
    if ~exist('incompatible_events', 'var')
        conditions_ok = cat(3, sites.conditions_valid);
        incompatible_events = ~any(conditions_ok, 3);
    end
    sites = ecg_bna_population_label_site_targets(sites, cfg);
end
targets = unique({sites.target});

%% Computing the Target-wise averaging of total available sites
if reprocess2
    for t = 1: length(targets)
        sites_for_this_target=arrayfun(@(x) any(strfind(x.target,targets{t})),sites);
        target_sites = sites(sites_for_this_target);
        if isempty(target_sites)
            tar(t).target = targets{t};
            tar(t).nSites = 0;
            tar(t).nSitesLoaded = 0;
            tar(t).con = struct('cond_name', {}, 'concat', {});
            continue
        end
        condition=vertcat(target_sites.condition);
        
        for c = 1:size(condition,2)
            events=cat(1,condition(:,c).event);
            
            concat.nTriggers=round(mean(reshape([events.nTriggers],size(events)),1));
            
            concat.evoked          = [];
            concat.evoked_abs      = [];
            concat.evoked_abs_25   = [];
            concat.evoked_abs_75   = [];
            concat.evoked_25       = [];
            concat.evoked_75       = [];
            concat.evoked_sig      = [];
            concat.evoked_time     = [];
            concat.evoked_std      = [];
            concat.evoked_abs_std      = [];
            
            for e = 1:numel(cfg.WINDOWS)
                evoked = as_time_rows(cat(3, events(:, e).evoked));
                evoked_observed = as_time_rows(cat(3, events(:, e).evoked_observed));
                evoked_surrogate = as_time_rows(cat(3, events(:, e).evoked_surrogate));
                evoked_sig_sites = as_time_rows(cat(3, events(:, e).evoked_sig));
                keep=reshape(any(isfinite(evoked),2),1,[]);
                if any(keep)
                    evoked=evoked(:,:,keep);
                    evoked_observed=evoked_observed(:,:,keep);
                    evoked_surrogate=evoked_surrogate(:,:,keep);
                    evoked_sig_sites=evoked_sig_sites(:,:,keep);
                end
                
                
                E.evoked_time      = events(1,e).time;
                E.evoked_p= ecg_bna_population_significant_n_bins(evoked_sig_sites, E.evoked_time);
                E.nTriggers     = mean(cat(3, events(:, e).nTriggers), 3, 'omitnan');
                E.evoked           = mean(evoked,3,'omitnan');
                E.evoked_observed      = mean(evoked_observed,3,'omitnan');
                E.evoked_surrogate  = mean(evoked_surrogate,3,'omitnan');
                E.evoked_abs       = mean(abs(evoked),3,'omitnan');
                E.evoked_abs_sterr = std(abs(evoked),0,3,'omitnan') ./ sqrt(max(sum(isfinite(evoked),3),1));
                E.evoked_abs_25    = prctile(abs(evoked),25,3);
                E.evoked_abs_75    = prctile(abs(evoked),75,3);
                E.evoked_25        = prctile(evoked,25,3);
                E.evoked_75        = prctile(evoked,75,3);
                E.evoked_std       = std(evoked,0,3,'omitnan');
                E.evoked_observed_std  = std(evoked_observed,0,3,'omitnan');
                E.evoked_sterr     = E.evoked_std ./ sqrt(max(sum(isfinite(evoked),3),1));
                E.evoked_observed_sterr= E.evoked_observed_std ./ sqrt(max(sum(isfinite(evoked_observed),3),1));
                E.evoked_observed_abs  = mean(abs(evoked_observed),3,'omitnan');
                E.evoked_observed_abs_std  = std(abs(evoked_observed),0,3,'omitnan');
                E.evoked_observed_abs_sterr  = E.evoked_observed_abs_std ./ sqrt(max(sum(isfinite(evoked_observed),3),1));
                E.evoked_sig       = mean(evoked_sig_sites,3,'omitnan');
                E.evoked_abs_std   = std(abs(evoked),0,3,'omitnan');
                E.evoked_sig_signed= mean(evoked_sig_sites.*sign(evoked),3,'omitnan');
                [E.evoked_popsig, E.evoked_poppval]=ecg_bna_population_significance_normalized_parametric(evoked);
                   
                
                E.evoked_sig       = E.evoked_sig*100;
                E.evoked_sig_signed= E.evoked_sig_signed*100;
                
                NaNseparator=100/25;
                concat.evoked          = cat(2, concat.evoked,        E.evoked,        nan(size(E.evoked, 1),        NaNseparator));
                concat.evoked_25       = cat(2, concat.evoked_25,     E.evoked_25,	  nan(size(E.evoked_25, 1),     NaNseparator));
                concat.evoked_75       = cat(2, concat.evoked_75,     E.evoked_75,	  nan(size(E.evoked_75, 1),     NaNseparator));
                concat.evoked_abs      = cat(2, concat.evoked_abs,    E.evoked_abs,    nan(size(E.evoked_abs, 1),    NaNseparator));
                concat.evoked_abs_25   = cat(2, concat.evoked_abs_25, E.evoked_abs_25, nan(size(E.evoked_abs_25, 1), NaNseparator));
                concat.evoked_abs_75   = cat(2, concat.evoked_abs_75, E.evoked_abs_75, nan(size(E.evoked_abs_75, 1), NaNseparator));
                
                concat.evoked_sig      = cat(2, concat.evoked_sig,    E.evoked_sig,    nan(size(E.evoked_sig, 1),    NaNseparator));
                concat.evoked_std      = cat(2, concat.evoked_std,    E.evoked_std,	  nan(size(E.evoked_std, 1),    NaNseparator));
                concat.evoked_abs_std  = cat(2, concat.evoked_abs_std,E.evoked_abs_std,nan(size(E.evoked_abs_std, 1),NaNseparator));
                concat.evoked_time     = [concat.evoked_time, E.evoked_time, nan(1, NaNseparator)];
                
                eventname=cfg.WINDOWS(e).name;
                tar(t).con(c).(eventname)=E;
            end
            tar(t).con(c).cond_name = cfg.CONDITIONS(c).name;
            tar(t).con(c).concat=concat;
        end
        tar(t).target = targets{t};
        tar(t).nSites = count_finite_sites(target_sites);
        tar(t).nSitesLoaded = numel(target_sites);
    end
    save(fileName2,'tar')
else
    load(fileName2);
end
%% plotting the results:
plot_nan_sep = round(100/25);
cond = {cfg.CONDITIONS.name};
if ~exist('incompatible_events', 'var')
    if isfile(fileName)
        incompatible_events = load(fileName, 'incompatible_events').incompatible_events;
    else
        incompatible_events = false(length(cond), numel(cfg.WINDOWS));
    end
end
plot_names={'MUA','MUA significance','MUA signed_signficance'};

% Smoothing Kernel here:
win = 1:cfg.lfp.smoothWin; win=win-(numel(win)+1)/2;
half_win = ceil(size(win,2)/2)-1;
gaussian_kernel=normpdf(win,0,numel(win)/6);
gaussian_kernel=gaussian_kernel/sum(gaussian_kernel);


% figure 1 - overview
for t = 1: length(targets)
    if tar(t).nSites == 0
        continue;
    end
    for c = 1:length(cond)
        evoked_time = tar(t).con(c).concat.evoked_time;
        tfr_events = ecg_bna_build_plot_time_events(cfg, evoked_time, plot_nan_sep);
        
        evoked=tar(t).con(c).concat.evoked;
        evoked_std=tar(t).con(c).concat.evoked_std;
        %evoked_se=sterr(evoked,3,0);
        percentile25=tar(t).con(c).concat.evoked_25;
        percentile75=tar(t).con(c).concat.evoked_75;
        percentile25(isnan(percentile25))=0;
        percentile75(isnan(percentile75))=0;
        
        % create figure
        h(c,t) = figure('units','normalized','position',[0 0 1 1]);
        
        %========================== LFP evoked Potential ==================== %
        
        sp=1;
        sph(c,sp,t)=subplot(2,1,sp);
        ax=sph(c,sp,t);
        hold on;
        lineProps={'color',[0 0 1]};
        ecg_bna_shaded_error_concat(ax, evoked, evoked_std, tfr_events, lineProps, ...
            'HalfWin', half_win, 'GaussianKernel', gaussian_kernel);
        %plot(repmat(time,size(tar(t).con(c).evoked_avg,1),1)', squeeze(smoothed_mean)')
        
        xlabel('Time(s)'); ylabel('MUA evoked Potential');
        title(plot_names{sp},'fontsize',10,'interpreter','none');
        ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)

        sp=2;
        sph(c,sp,t)=subplot(2,1,sp);
        ax=sph(c,sp,t);
        hold on;
        smoothed_sig=smoothit(tar(t).con(c).concat.evoked_sig,half_win,gaussian_kernel);
        plot(1:size(smoothed_sig,2),smoothed_sig,'color',[0 0 1]);
        xlabel('Time(s)'); ylabel('sig. MUA [% of sites]');
        title(plot_names{2},'fontsize',10,'interpreter','none');
        ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)
        
        results_file{c} = fullfile(cfg.fldr.MUA_root, [cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-','avg of ',num2str(tar(t).nSites),' of ',num2str(tar(t).nSitesLoaded),' sites ',withunits]);
        sgtitle(h(c,t),[ cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-avg of ',num2str(tar(t).nSites),' of ',num2str(tar(t).nSitesLoaded),' sites ' ,withunits], 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
        
        exportgraphics(h(c,t), [results_file{c} '.pdf'], 'ContentType', 'vector');
    end
end
close all,
clear results_file sph h collim


% same as figure 1, but separately for each event
plot_names={'MUA','MUA significance','MUA absolute','MUA signed_signficance'};
for e=1:numel(cfg.WINDOWS)
    E=cfg.WINDOWS(e).name;
    
    for t = 1: length(targets)
        if tar(t).nSites == 0
            continue;
        end
        for c = 1:length(cond)
            if incompatible_events(c, e)
                continue;
            end
            h(c,t) = figure('units','normalized','position',[0 0 1 1]);
            
            evoked_time                = tar(t).con(c).(E).evoked_time;
            plot_time_stub(1).tfr_time = evoked_time;
            plot_time_stub(1).event_name = cfg.WINDOWS(e).name;
            tfr_events = ecg_bna_build_plot_time_events(cfg, plot_time_stub, plot_nan_sep);
            
            %========================== MUA evoked Potential ==================== %
            evoked=tar(t).con(c).(E).evoked;
            evoked_abs=tar(t).con(c).(E).evoked_abs;
            evoked_std=tar(t).con(c).(E).evoked_std;
            evoked_sterr=tar(t).con(c).(E).evoked_sterr;
            evoked_abs_std=tar(t).con(c).(E).evoked_abs_std;
            evoked_abs_sterr=tar(t).con(c).(E).evoked_abs_sterr;
            %evoked_se=sterr(evoked,3,0);
            percentile25=tar(t).con(c).(E).evoked_25;
            percentile75=tar(t).con(c).(E).evoked_75;
            percentile25(isnan(percentile25))=0;
            percentile75(isnan(percentile75))=0;
           
            %========================== evoked  ==================== %
            sp=1;
            sph(c,sp,t)=subplot(2,2,sp);
            ax=sph(c,sp,t);
            hold on;
            lineProps={'color',[0 0 1]};
            ecg_bna_shaded_error_concat(ax, evoked, evoked_sterr, tfr_events, lineProps, ...
                'HalfWin', half_win, 'GaussianKernel', gaussian_kernel);
            %plot(repmat(time,size(tar(t).con(c).evoked_avg,1),1)', squeeze(smoothed_mean)')
            xlabel('Time(s)'); ylabel('MUA evoked Potential');
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)            
            
            
            %========================== evoked significance ==================== %
            evoked_sig=tar(t).con(c).(E).evoked_sig;
            smoothed_mean=smoothit(evoked_sig,half_win,gaussian_kernel);          
            
            sp=2;
            sph(c,sp,t)=subplot(2,2,sp);
            ax=sph(c,sp,t);
            hold on;
            plot(1:numel(smoothed_mean),smoothed_mean,'color',[0 0 1]);
            
            xlabel('Time(s)'); ylabel('sig. MUA [% of sites]');
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)   
            
            
            %========================== evoked abs  ==================== %
            sp=3;
            sph(c,sp,t)=subplot(2,2,sp);
            ax=sph(c,sp,t);
            hold on;
            lineProps={'color',[0 0 1]};
            ecg_bna_shaded_error_concat(ax, evoked_abs, evoked_abs_sterr, tfr_events, lineProps, ...
                'HalfWin', half_win, 'GaussianKernel', gaussian_kernel);
            %plot(repmat(time,size(tar(t).con(c).evoked_avg,1),1)', squeeze(smoothed_mean)')
            xlabel('Time(s)'); ylabel('MUA Absolute');
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)            
            
            
            %========================== evoked significance ==================== %
            evoked_sig=tar(t).con(c).(E).evoked_sig_signed;
            smoothed_mean=smoothit(evoked_sig,half_win,gaussian_kernel);          
            
            sp=4;
            sph(c,sp,t)=subplot(2,2,sp);
            ax=sph(c,sp,t);
            hold on;
            plot(1:numel(smoothed_mean),smoothed_mean,'color',[0 0 1]);
            
            xlabel('Time(s)'); ylabel('signed sig. MUA [% of sites]');
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)   
            
            
            
            results_file{c,t} = fullfile(cfg.fldr.MUA_root, [cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-','avg of ',num2str(tar(t).nSites),' sites ',withunits]);
            sgtitle(h(c,t),[ cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-avg of ',num2str(tar(t).nSites),' sites ' ,withunits], 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
            exportgraphics(h(c,t), [results_file{c,t} '.pdf'], 'ContentType', 'vector');
        end
        
    end
    
end
close all,

clear results_file sph h collim



% same as figure 1, but separately for each event
plot_names={'MUA','MUA significance','MUA absolute','MUA signed_signficance'};
for e=1:numel(cfg.WINDOWS)
    E=cfg.WINDOWS(e).name;
    
    for t = 1: length(targets)
        if tar(t).nSites == 0
            continue;
        end
        for c = 1:length(cond)
            if incompatible_events(c, e)
                continue;
            end
            h(c,t) = figure('units','normalized','position',[0 0 1 1]);
            
            evoked_time                = tar(t).con(c).(E).evoked_time;
            plot_time_stub(1).tfr_time = evoked_time;
            plot_time_stub(1).event_name = cfg.WINDOWS(e).name;
            tfr_events = ecg_bna_build_plot_time_events(cfg, plot_time_stub, plot_nan_sep);
            
            %========================== MUA evoked Potential ==================== %
            evoked=tar(t).con(c).(E).evoked_observed;
            evoked_abs=tar(t).con(c).(E).evoked_observed_abs;
            evoked_std=tar(t).con(c).(E).evoked_observed_std;
            evoked_sterr=tar(t).con(c).(E).evoked_observed_sterr;
            evoked_abs_std=tar(t).con(c).(E).evoked_observed_abs_std;
            evoked_abs_sterr=tar(t).con(c).(E).evoked_observed_abs_sterr;
            %evoked_se=sterr(evoked,3,0);
            percentile25=tar(t).con(c).(E).evoked_25;
            percentile75=tar(t).con(c).(E).evoked_75;
            percentile25(isnan(percentile25))=0;
            percentile75(isnan(percentile75))=0;
           
            %========================== evoked  ==================== %
            sp=1;
            sph(c,sp,t)=subplot(2,2,sp);
            ax=sph(c,sp,t);
            hold on;
            lineProps={'color',[0 0 1]};
            ecg_bna_shaded_error_concat(ax, evoked, evoked_sterr, tfr_events, lineProps, ...
                'HalfWin', half_win, 'GaussianKernel', gaussian_kernel);
            %plot(repmat(time,size(tar(t).con(c).evoked_avg,1),1)', squeeze(smoothed_mean)')
            xlabel('Time(s)'); ylabel('MUA evoked Potential');
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)            
            
            
            %========================== evoked significance ==================== %
            evoked_sig=tar(t).con(c).(E).evoked_sig;
            smoothed_mean=smoothit(evoked_sig,half_win,gaussian_kernel);          
            
            sp=2;
            sph(c,sp,t)=subplot(2,2,sp);
            ax=sph(c,sp,t);
            hold on;
            plot(1:numel(smoothed_mean),smoothed_mean,'color',[0 0 1]);
            
            xlabel('Time(s)'); ylabel('sig. MUA [% of sites]');
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)   
            
            
            %========================== evoked abs  ==================== %
            sp=3;
            sph(c,sp,t)=subplot(2,2,sp);
            ax=sph(c,sp,t);
            hold on;
            lineProps={'color',[0 0 1]};
            ecg_bna_shaded_error_concat(ax, evoked_abs, evoked_abs_sterr, tfr_events, lineProps, ...
                'HalfWin', half_win, 'GaussianKernel', gaussian_kernel);
            %plot(repmat(time,size(tar(t).con(c).evoked_avg,1),1)', squeeze(smoothed_mean)')
            xlabel('Time(s)'); ylabel('MUA Absolute');
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)            
            
            
            %========================== evoked significance ==================== %
            evoked_sig=tar(t).con(c).(E).evoked_sig_signed;
            smoothed_mean=smoothit(evoked_sig,half_win,gaussian_kernel);          
            
            sp=4;
            sph(c,sp,t)=subplot(2,2,sp);
            ax=sph(c,sp,t);
            hold on;
            plot(1:numel(smoothed_mean),smoothed_mean,'color',[0 0 1]);
            
            xlabel('Time(s)'); ylabel('signed sig. MUA [% of sites]');
            title(plot_names{sp},'fontsize',10,'interpreter','none');
            ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)   
            
            
            
            results_file{c,t} = fullfile(cfg.fldr.MUA_root, ['observed_' cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-','avg of ',num2str(tar(t).nSites),' sites ',withunits]);
            sgtitle(h(c,t),[ cfg.monkey,'-',targets{t},'-',tar(t).con(c).cond_name,'-',E,'-avg of ',num2str(tar(t).nSites),' sites ' ,withunits], 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
            exportgraphics(h(c,t), [results_file{c,t} '.pdf'], 'ContentType', 'vector');
        end
        
    end
    
end
close all,


% MUA significance summary figure
for e=1:numel(cfg.WINDOWS)
    E=cfg.WINDOWS(e).name;
    
    h(e) = figure('units','normalized','position',[0 0 1 1]);
    k = 0;
    for t = 1: length(targets)
        if tar(t).nSites == 0
            continue;
        end
        for c = 1:length(cond)
            if incompatible_events(c, e)
                continue;
            end
            k = k + 1;
            evoked_time                = tar(t).con(c).(E).evoked_time;
            evoked_p                   = tar(t).con(c).(E).evoked_p;
            if evoked_p<0.001
                ptoplot='<0.001';
            else
                ptoplot=num2str(round(evoked_p*1000)/1000);
            end
            plot_time_stub(1).tfr_time = evoked_time;
            plot_time_stub(1).event_name = cfg.WINDOWS(e).name;
            tfr_events = ecg_bna_build_plot_time_events(cfg, plot_time_stub, plot_nan_sep);      
            
            
            %========================== evoked significance ==================== %
            evoked_sig=tar(t).con(c).(E).evoked_sig;
            smoothed_mean=smoothit(evoked_sig,half_win,gaussian_kernel);          
            
            sp=2;
            sph(c,sp,t)=subplot(length(targets), length(cond), k);
            ax=sph(c,sp,t);
            hold on;
            plot(1:numel(smoothed_mean),smoothed_mean,'color',[0 0 1]);
            
            xlabel('Time(s)'); ylabel('sig. MUA [% of sites]');
            title([targets{t} '-' cond{c} '-' num2str(tar(t).nSites) 'sites-p=' ptoplot],'fontsize',10,'interpreter','none');
            ecg_bna_apply_event_time_axis(ax, tfr_events, get(ax, 'ylim'), diff(get(ax, 'ylim')) / 8)   
            
        end
    end
    results_file = fullfile(cfg.fldr.MUA_root, [cfg.monkey,'-',E,'-sigNbinstesting-',withunits]);
    exportgraphics(h(e), [results_file '.pdf'], 'ContentType', 'vector');
end
close all,


clear results_file sph h collim

clc

end



function x = as_time_rows(x)
% Put time on dim 2: [T x 1 x N] and [1 x T x N] both become [1 x T x N].
if size(x,1) > 1 && size(x,2) == 1
    x = permute(x, [2 1 3]);
end
x = reshape(x, 1, size(x,2), []);
end

function n = count_finite_sites(target_sites)
n = 0;
for i = 1:numel(target_sites)
    finite = false;
    for c = 1:numel(target_sites(i).condition)
        ev = target_sites(i).condition(c).event;
        for e = 1:numel(ev)
            if isfield(ev(e), 'evoked') && any(isfinite(ev(e).evoked(:)))
                finite = true;
            end
        end
    end
    n = n + finite;
end
end

function out=smoothit(in,half_win,gaussian_kernel)
concat_input = cat(2,(in(:,half_win:-1:1)),in);
concat_input = cat(2,concat_input, (in(:,end:-1:end-half_win+1)));
for k=1:size(concat_input,1)
    jnk(k,:)= conv(squeeze(concat_input(k,:)),gaussian_kernel,'same');
end
out = jnk(:,half_win+1:end-half_win);
end

