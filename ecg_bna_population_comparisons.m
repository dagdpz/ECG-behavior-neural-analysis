function ecg_bna_population_comparisons(cfg)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This file is updated on 23.07.25
% based on the configurations of the data that was generated for:
% "grand_average_wo combine_hemispheres_LFP real_New GrandAvg version "
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%
reprocess = cfg.population.reprocess_dat;
reprocess2 = cfg.population.reprocess_comparisons;
startfreq = cfg.population.start_freq_hz;
map_field = ecg_bna_population_map_field(cfg);

% compare_targets: Nx2 cell; compare_conditions: {{groupA, groupB}, ...} (indices into CONDITIONS)
target_comparisons = cfg.lfp.compare_targets;
condition_comparisons = cfg.lfp.compare_conditions;
if ~isfield(cfg.lfp, 'compare_targets') || isempty(cfg.lfp.compare_targets)
    target_comparisons = {};
end
if isempty(condition_comparisons)
    condition_comparisons = {};
end


targets = lower(cfg.targets);
target_combined = unique(targets);

monkeys=cfg.monkeys; %{'Bacchus','Magnus'};
combine_monkeys=cfg.combine_monkeys;

switch combine_monkeys
    case 0
        monkey_label='per_monkey';
    case 1
        monkey_label='monkeys_combined';
        monkeys={'all'};
end


conditions={cfg.CONDITIONS.name};



%% frequencies !
colsbp = cool(length(cfg.lfp.frequency_bands));
fbx=find(cfg.lfp.frequency_bands(:,1)>=startfreq,1,'first');
frequency_bands=cfg.lfp.frequency_bands(fbx:end,:);
%freqName = cfg.lfp.freqName(fbx:end);
colsbp=colsbp(fbx:end,:);
freqb=num2cell(strcat(num2str(round(frequency_bands(:,1))), '-',num2str(round(frequency_bands(:,2))), ' Hz'),2);
fx=find(cfg.lfp.foi>=startfreq,1,'first');
freq = cfg.lfp.foi(fx:end);

if reprocess
    DAT = struct();
    D = struct();
    for m = 1:numel(monkeys)
        monkey = monkeys{m};
        D.(monkey).sites = ecg_bna_population_load_site_mats(cfg, monkey, targets);
    end

    for t = 1:numel(target_combined)
        target = target_combined{t};
        for m = 1:numel(monkeys)
            monkey = monkeys{m};
            if ~isfield(D, monkey) || isempty(D.(monkey).sites)
                continue;
            end
            sites_all = D.(monkey).sites;
            tars = lower({sites_all.target});
            tar = ~cellfun(@isempty, strfind(tars, target));
            sites = sites_all(tar);
            if isempty(sites)
                continue;
            end
            for c = 1:numel(conditions)
                condition = conditions{c};
                for e = 1:numel(cfg.WINDOWS)
                    [pow_stack, itpc_stack, ~] = ecg_bna_population_stack_condition_event( ...
                        sites, c, e, map_field);
                    DAT.(monkey).(target).(condition).event(e).itpc = itpc_stack;
                    DAT.(monkey).(target).(condition).event(e).pow = pow_stack;
                end
            end
        end
    end

    save(fullfile(cfg.fldr.LFP_root, ['Population_for_comparisons_' monkey_label]), 'DAT', 'map_field');
else
    load(fullfile(cfg.fldr.LFP_root, ['Population_for_comparisons_' monkey_label]), 'DAT');
    if ~exist('map_field', 'var')
        map_field = ecg_bna_population_map_field(cfg);
    end
end

if reprocess2
    if ~exist('D', 'var') || isempty(fieldnames(D))
        D = struct();
        for m = 1:numel(monkeys)
            D.(monkeys{m}).sites = ecg_bna_population_load_site_mats(cfg, monkeys{m}, targets);
        end
    end
    params = {'pow', 'itpc'};
    comps = struct();
    for m = 1:numel(monkeys)
        monkey = monkeys{m};
        if ~isfield(D, monkey) || isempty(D.(monkey).sites)
            continue;
        end
        for p = 1:numel(params)
            par = params{p};
            %% condition_comparisons (paired sites: same electrodes in both conds)
            if ~isempty(condition_comparisons)
                for t = 1:numel(target_combined)
                    target = target_combined{t};
                    sites_all = D.(monkey).sites;
                    tars = lower({sites_all.target});
                    tar = ~cellfun(@isempty, strfind(tars, target));
                    sites = sites_all(tar);
                    for e = 1:numel(cfg.WINDOWS)
                        for c = 1:numel(condition_comparisons)
                            pair = condition_comparisons{c};
                            idxA = pair{1}(:).';
                            idxB = pair{2}(:).';
                            [p1, p2, i1, i2, n_pair] = ecg_bna_population_stack_paired_conditions( ...
                                sites, idxA, idxB, e, map_field);
                            if isempty(p1)
                                continue;
                            end
                            switch par
                                case 'pow'
                                    stack_a = p1;
                                    stack_b = p2;
                                case 'itpc'
                                    stack_a = i1;
                                    stack_b = i2;
                            end
                            nA = strjoin({cfg.CONDITIONS(idxA).name}, '+');
                            nB = strjoin({cfg.CONDITIONS(idxB).name}, '+');
                            compname = [target '_' nA '-' nB];
                            [mean_diff, sig, t_map] = ecg_bna_cluster_test_two_sample( ...
                                stack_a, stack_b, 'paired', cfg);
                            comps.(monkey).(par).conditions(c).(target).event(e).mean_diff = mean_diff;
                            comps.(monkey).(par).conditions(c).(target).event(e).sig = sig;
                            comps.(monkey).(par).conditions(c).(target).event(e).t_map = t_map;
                            comps.(monkey).(par).conditions(c).(target).event(e).name = compname;
                            comps.(monkey).(par).conditions(c).(target).event(e).nsites = num2str(n_pair);
                        end
                    end
                end
            end

            %% target_comparisons
            count = 0;
            if isempty(target_comparisons)
                continue;
            end
            for t = 1:size(target_comparisons, 1)
                tar1=target_comparisons{t,1};
                tar2=target_comparisons{t,2};
                
                for c=1:numel(conditions)
                    count=count+1;
                    condition=conditions{c};
                    
                    for e = 1:numel(cfg.WINDOWS)
                        if ~isfield(DAT, monkey) || ~isfield(DAT.(monkey), tar1) ...
                                || ~isfield(DAT.(monkey), tar2) ...
                                || ~isfield(DAT.(monkey).(tar1), condition)
                            continue;
                        end
                        c1 = DAT.(monkey).(tar1).(condition).event(e).(par);
                        c2 = DAT.(monkey).(tar2).(condition).event(e).(par);
                        if isempty(c1) || isempty(c2)
                            continue;
                        end
                        [mean_diff, sig, t_map] = ecg_bna_cluster_test_two_sample(c1, c2, 'unpaired', cfg);
                        
                        compname=[tar1 '-' tar2];
                        
                        comps.(monkey).(par).nuclei(count).(condition).event(e).mean_diff=mean_diff;
                        comps.(monkey).(par).nuclei(count).(condition).event(e).sig=sig;
                        comps.(monkey).(par).nuclei(count).(condition).event(e).t_map=t_map;
                        comps.(monkey).(par).nuclei(count).(condition).event(e).name=compname;
                        comps.(monkey).(par).nuclei(count).(condition).event(e).nsites=[num2str(size(c1,1)) '/' num2str(size(c2,1))];
                    end
                    
                end
            end
        end
    end
    
    save(fullfile(cfg.fldr.LFP_root, ['Comparisons_' monkey_label]), 'comps');
else
    load(fullfile(cfg.fldr.LFP_root, ['Comparisons_' monkey_label]), 'comps');
    if ~exist('D', 'var')
        D = struct();
        for m = 1:numel(monkeys)
            monkey = monkeys{m};
            D.(monkey).sites = ecg_bna_population_load_site_mats(cfg, monkey, targets);
        end
    end
end



%% append events for concatenated plotting (all WINDOWS on one subplot)
% Per-event windows are concatenated with NaN gaps; t=0 is marked per segment
% (same convention as ecg_bna_plots_per_site.m).

%% plot (only when comparisons were configured and comps exist)
if isempty(condition_comparisons) && isempty(target_comparisons)
    fprintf(['ecg_bna_population_comparisons: skip plots — ' ...
        'cfg.lfp.compare_conditions and compare_targets are empty.\n']);
    return;
end
if ~exist('D', 'var') || isempty(fieldnames(D))
    D = struct();
    for m = 1:numel(monkeys)
        D.(monkeys{m}).sites = ecg_bna_population_load_site_mats(cfg, monkeys{m}, targets);
    end
end

if ~exist('comps', 'var') || isempty(fieldnames(comps))
    warning('ecg_bna_population_comparisons:NoComps', ...
        'No comparison results in comps (check site mats, DAT, and compare_* settings).');
    return;
end

comparisons = {'nuclei', 'conditions'};
params = {'pow', 'itpc'};

for p = 1:numel(params)
    par=params{p};
    for c=1:numel(comparisons)
        comp=comparisons{c};
        comp_valid=1;
        
        clear sph cb
        h = figure('units','normalized','position',[0 0 1 1]);
        
        for m = 1:numel(monkeys)
            monkey = monkeys{m};
            M = monkey(1);
            if ~isfield(comps, monkey) || ~isfield(comps.(monkey), par) ...
                    || ~isfield(comps.(monkey).(par), comp)
                comp_valid = 0;
                continue;
            end
            
            DM=comps.(monkey).(par).(comp);
            for d=1:numel(DM)
                DMC=DM(d);
                
                switch comp
                    case 'nuclei'
                        second_levels=conditions;
                    case 'conditions'
                        second_levels=target_combined;
                end
                
                for t=1:numel(second_levels)
                    DMT=DMC.(second_levels{t});
                    [mean_diff_cat, sig_cat, tfr_events] = concat_comparison_events( ...
                        DMT.event, cfg, D.(monkey).sites);
                    DME = DMT.event(1);
                    
                    switch comp
                        case 'nuclei'
                            nc=numel(cfg.CONDITIONS);
                            nr=numel(monkeys)*numel(target_comparisons);
                            spi=(m-1)*numel(DM)+(t-1)*numel(DM)*numel(monkeys)+d;
                        case 'conditions'
                            nc=numel(condition_comparisons);
                            nr=numel(monkeys)*numel(target_combined);
                            spi=(m-1)*numel(DM)+(t-1)*numel(DM)*numel(monkeys)+d;
                    end
                    [I,J] = ind2sub([nc,nr],spi);
                    sph(J,I)=subplot(nr,nc,spi);
                    ax=sph(J,I);
                    if m==1 && t==1 && c==2
                        title(DME.name,'interpreter','none');
                    end
                    if m==1 && d==1 && c==1
                        title(second_levels{t},'interpreter','none')
                    end
                    if d==1 && c==2
                        ylabel({['Monkey ' M],[second_levels{t} '-' DME.nsites ' sites'],'Frequency (Hz)'});
                    end
                    if t==1 && c==1
                        ylabel({['Monkey ' M],[DME.name  '-' DME.nsites ' sites'],'Frequency (Hz)'});
                    end
                    
                    if m==numel(monkeys) && t==numel(second_levels)
                        xlabel('Time relative to event (s)');
                    end
                    toplot=comparison_log_plot_scale(mean_diff_cat);
                    sigplot=sig_cat;
                    
                    axis square
                    hold on
                    
                    ecg_bna_plot_tfr_image_with_gaps(ax, toplot);
                    set(ax,'YDir','normal');
                    significance = double(sigplot);
                    ecg_bna_draw_outlines(significance==1,'r')
                    ecg_bna_draw_outlines(significance==-1,'b')
                    
                    % horizontal lines to separate frequency bands
                    fbandstart = unique(frequency_bands(:))';
                    fbandstart_idx = zeros(size(fbandstart));
                    for f = fbandstart
                        f_idx = find(abs(freq - f) == min(abs(freq - f)), 1, 'first');
                        line([tfr_events.startsamples' tfr_events.endsamples']-1/2, [f_idx f_idx], ...
                            'color', 'k', 'linestyle', '--', 'HandleVisibility', 'off');
                        fbandstart_idx(fbandstart == f) = f_idx;
                    end
                    
                    set(ax,'TickDir','out')
                    set(ax, 'ytick', fbandstart_idx);
                    set(ax, 'yticklabel', fbandstart);
                    set(ax, 'ylim', [0.5,numel(freq) + 0.5]);
                    add_comparison_ticks_and_labels(tfr_events, [0.5, numel(freq) + 0.5], 8);
                    set(ax, 'xlim', [0 size(toplot,2)]);
                    box on
                end
            end
        end
        
        if ~comp_valid
            close(h)
            continue;
        end
        
        %% adjusting limits
        C_lim=get(sph,'clim');
        if isa(C_lim,'cell')
            c_lim=max(abs([C_lim{:}]));
        else
            c_lim=max(abs(C_lim));
        end
        
        figure(h)
        for sp2= 1:size(sph,1)
            for sp3= 1:size(sph,2)
                ax=sph(sp2,sp3);
                if isempty(ax) || ~ishandle(ax)
                    continue
                end
                subplot(ax);
                clim = [-c_lim, c_lim];
                cb = ecg_bna_apply_tfr_colormap(ax, par, clim, ...
                    'Style', 'summary', ...
                    'PlotMethod', 'normalized', ...
                    'Colorbar', true, ...
                    'ColorbarTitle', ['n. ' par], ...
                    'ColorbarOffset', [0.05, 0, 0, 0]);
                [cb_ticks, cb_labels] = comparison_log_colorbar_ticks(c_lim);
                cb.Ticks = cb_ticks;
                cb.TickLabels = cb_labels;
            end
        end
        
        event_suffix = strjoin({cfg.WINDOWS.name}', '_');
        results_file=fullfile(cfg.fldr.LFP_population, ...
            [monkey_label '_' par '_' comp '_' event_suffix]);
        wanted_size=[50 30];
        set(h, 'Paperunits','centimeters','PaperSize', wanted_size,'PaperPositionMode', 'manual','PaperPosition', [0 0 wanted_size]);
        exportgraphics(h, [results_file '.pdf'], 'ContentType', 'vector');
        close(h);
    end
end

end

function [mean_diff, significance, tfr_events] = concat_comparison_events(events, cfg, sites)
% Concatenate per-event comparison maps with NaN gaps (per-site convention).
% sites — triggered_site_data list; tfr_time for window e from any site (same SR).
NaNseparator = round(100/25);

mean_diff = [];
significance = [];
con_data = struct('tfr_time', {}, 'event_name', {});

for e = 1:numel(events)
    md = squeeze(events(e).mean_diff);
    sg = squeeze(events(e).sig);

    tfr_time_e = ecg_bna_population_any_tfr_time(sites, e);
    if size(md, 2) ~= numel(tfr_time_e)
        error('ecg_bna_population_comparisons:TimeSizeMismatch', ...
            'event(%d) mean_diff width (%d) ~= numel(tfr_time) (%d).', ...
            e, size(md, 2), numel(tfr_time_e));
    end

    con_data(e).tfr_time = tfr_time_e;
    if isfield(cfg, 'WINDOWS') && numel(cfg.WINDOWS) >= e
        con_data(e).event_name = cfg.WINDOWS(e).name;
    end

    mean_diff = cat(2, mean_diff, md, nan(size(md, 1), NaNseparator));
    significance = cat(2, significance, sg, nan(size(sg, 1), NaNseparator));
end

tfr_events = ecg_bna_build_plot_time_events(cfg, con_data, NaNseparator);
end

function add_comparison_ticks_and_labels(events, ylm, stp)
% Event onset lines, event name labels, and regular time-axis ticks.
event_onsets = events.onset;
event_names = events.name;

for so = event_onsets
    line([so so], ylm, 'color', 'k', 'HandleVisibility', 'off');
    event_name = event_names{event_onsets == so};
    event_name = strrep(event_name, '_', ' ');
    xl = xlim;
    text(so + 0.02 * diff(xl), ylm(1) + stp, event_name, 'fontsize', 8, 'fontweight', 'bold');
end

set(gca, 'xtick', events.ticksamples);
tick_labels = arrayfun(@(x) sprintf('%g', x), events.ticks, 'UniformOutput', false);
set(gca, 'xticklabel', tick_labels, 'fontsize', 6);
end

function y = comparison_log_plot_scale(x)
% Piecewise log display scale for normalized comparison maps.
% |x| <= 1: unchanged; |x| > 1: sign(x) * (log2(|x|) + 1)
y = x;
pos = x > 1;
neg = x < -1;
y(pos) = log2(x(pos)) + 1;
y(neg) = -(log2(abs(x(neg))) + 1);
end

function [tick_pos, tick_labels] = comparison_log_colorbar_ticks(c_lim)
% Symmetric colorbar ticks (plot scale) with pre-transform integer labels.
orig_ticks = [-1, 0, 1];
if c_lim > 1
    max_power = floor(c_lim - 1);
    pos_powers = 2.^(1:max_power);
    orig_ticks = [-fliplr(pos_powers), orig_ticks, pos_powers];
end
tick_pos = comparison_log_plot_scale(orig_ticks);
valid = abs(tick_pos) <= c_lim + 1e-6;
tick_pos = tick_pos(valid);
orig_ticks = orig_ticks(valid);
[tick_pos, sort_ix] = sort(tick_pos);
tick_labels = arrayfun(@num2str, orig_ticks(sort_ix), 'UniformOutput', false);
end
