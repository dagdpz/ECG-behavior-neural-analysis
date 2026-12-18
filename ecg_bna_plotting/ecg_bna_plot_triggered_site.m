function ecg_bna_plot_triggered_site(trig, cfg)
%PLOT_TRIGGERED_SITE  Per-site triggered plots (observed / surrogate / normalized).
%
% trig must include conditions_valid (set by ecg_bna_compute_triggered_variables).

if ~isfield(trig, 'conditions_valid')
    error('ecg_bna_plot_triggered_site:missingValidity', ...
        'trig.conditions_valid required; run ecg_bna_compute_triggered_variables first.');
end

conditions_valid = trig.conditions_valid;
close all;

if ~isempty(cfg.lfp.compare_conditions)
    for ncomp = 1:numel(cfg.lfp.compare_conditions)
        pair = cfg.lfp.compare_conditions{ncomp};
        idxA = pair{1}(:).';
        idxB = pair{2}(:).';
        if all(conditions_valid([idxA, idxB], :), 'all')
            labsA = {trig.condition(idxA).label};
            labsB = {trig.condition(idxB).label};
            comp_label = [strjoin(labsA, '&'), '_vs_', strjoin(labsB, '&')];
            cond = matlab.lang.makeValidName(comp_label, 'ReplacementStyle', 'underscore');
            % Condition contrasts: cluster diff lives in .observed only (no vs-surrogate .normalized).
            switch cfg.to_trigger
                case 'LFP'
                    plots_per_site(trig, cond, cfg, 'observed');
                case 'MUA'
                    plots_per_mua_site(trig, cond, cfg, 'observed');
            end
        end
    end
end

methods = cfg.plot.site_methods;
if ischar(methods)
    methods = {methods};
end
for mt = 1:numel(methods)
    switch cfg.to_trigger
        case 'LFP'
            plots_per_site(trig, 'condition', cfg, methods{mt});
        case 'MUA'
            plots_per_mua_site(trig, 'condition', cfg, methods{mt});
    end
end
close all
end

function plots_per_site( data, con,cfg, PlotMethod,varargin )

show_sig = plot_method_show_sig(cfg, PlotMethod);

results_folder=cfg.fldr.([cfg.to_trigger '_sites']);

% number of subplots required
plot_names={'POW','ITPC','Power_BP','ITPC_BP','LFP_Evoked','average phase'};
nsubplots=numel(plot_names);
ncolumns=2;
nrows=ceil(nsubplots/ncolumns);

%% Smoothing Kernel here:
win = 1:cfg.lfp.smoothWin; win=win-(numel(win)+1)/2;
half_win = ceil(size(win,2)/2)-1;
gaussian_kernel=normpdf(win,0,numel(win)/6);
gaussian_kernel=gaussian_kernel/sum(gaussian_kernel);

%% loop through conditions
for cn= 1:numel(data.(con))
    if isempty(fieldnames(data.(con)(cn))) || isempty(data.(con)(cn).event) % &&~isempty([sites_data(i).(con)(cn).event.evoked])
        continue
    end
    % this here is eventually indicating number of triggers for each alignment
    con_data=data.(con)(cn).event;
    
    % create figure
    h = figure('units','normalized','position',[0 0 1 1]);
    
    %    states_valid=[];
    collim{1}=[];
    collim{2}=[];
    collim{6}=[];
    
    % concatenate tfs for different state windows for plotting
    concat.pow = [];
    concat.pha = [];
    concat.itpc = [];
    concat.itpcbp = [];
    concat.powbp = [];
    concat.evoked = [];
    concat.pow_sgnf = [];
    concat.itpc_sgnf = [];
    concat.itpcbp_sgnf = [];
    concat.powbp_sgnf = [];
    concat.evoked_sgnf = [];
    concat.tfr_time = [];
    concat.evoked_time = [];
    concat.evoked_std = [];
    concat.freq  = cfg.lfp.foi; %% this is actually in the settings...
    
    %event_info = struct();
    NaNseparator = round(100/25);
    for e = 1:numel(cfg.WINDOWS)
        if show_sig
            pow_sgnf    = con_data(e).significance.pow;
            itpc_sgnf   = con_data(e).significance.itpc;
            itpcbp_sgnf = con_data(e).significance.itpcbp;
            powbp_sgnf  = con_data(e).significance.powbp;
            evoked_sgnf = con_data(e).significance.evoked;
        else
            pow_sgnf    = zeros(size(con_data(e).significance.pow), 'like', con_data(e).significance.pow);
            itpc_sgnf   = zeros(size(con_data(e).significance.itpc), 'like', con_data(e).significance.itpc);
            itpcbp_sgnf = zeros(size(con_data(e).significance.itpcbp), 'like', con_data(e).significance.itpcbp);
            powbp_sgnf  = zeros(size(con_data(e).significance.powbp), 'like', con_data(e).significance.powbp);
            evoked_sgnf = zeros(size(con_data(e).significance.evoked), 'like', con_data(e).significance.evoked);
        end
        
        pow_mean        =con_data(e).(PlotMethod).pow.mean;
        pha_mean        =con_data(e).(PlotMethod).pha.mean;
        itpc_mean       =con_data(e).(PlotMethod).itpc.mean;
        itpcbp_mean     =con_data(e).(PlotMethod).itpcbp.mean;
        powbp_mean      =con_data(e).(PlotMethod).powbp.mean;
        evoked_mean     =con_data(e).(PlotMethod).evoked.mean;
        evoked_std      =con_data(e).(PlotMethod).evoked.std;
        
        tfr_time=con_data(e).tfr_time;
        evoked_time=con_data(e).time;
        
        %% smooth here !
        itpcbp_mean =smooth_bp(itpcbp_mean, gaussian_kernel,half_win);
        powbp_mean  =smooth_bp(powbp_mean,  gaussian_kernel,half_win);
        evoked_mean =smooth_bp(evoked_mean, gaussian_kernel,half_win);
        evoked_std  =smooth_bp(evoked_std,  gaussian_kernel,half_win);
        
        % concatenate across events with a NaN separation in between
        concat.pow          = ecg_bna_cat_event_dim2(concat.pow, pow_mean, NaNseparator);
        concat.pha          = ecg_bna_cat_event_dim2(concat.pha, pha_mean, NaNseparator);
        concat.itpc         = ecg_bna_cat_event_dim2(concat.itpc, itpc_mean, NaNseparator);
        concat.itpcbp       = ecg_bna_cat_event_dim2(concat.itpcbp, itpcbp_mean, NaNseparator);
        concat.powbp        = ecg_bna_cat_event_dim2(concat.powbp, powbp_mean, NaNseparator);
        concat.evoked       = ecg_bna_cat_event_dim2(concat.evoked, evoked_mean, NaNseparator);
        concat.pow_sgnf     = ecg_bna_cat_event_dim2(concat.pow_sgnf, pow_sgnf, NaNseparator);
        concat.itpc_sgnf    = ecg_bna_cat_event_dim2(concat.itpc_sgnf, itpc_sgnf, NaNseparator);
        concat.itpcbp_sgnf  = ecg_bna_cat_event_dim2(concat.itpcbp_sgnf, itpcbp_sgnf, NaNseparator);
        concat.powbp_sgnf   = ecg_bna_cat_event_dim2(concat.powbp_sgnf, powbp_sgnf, NaNseparator);
        concat.evoked_sgnf  = ecg_bna_cat_event_dim2(concat.evoked_sgnf, evoked_sgnf, NaNseparator);
        concat.evoked_std   = ecg_bna_cat_event_dim2(concat.evoked_std, evoked_std, NaNseparator);

        concat.tfr_time     = [concat.tfr_time, tfr_time, nan(1, NaNseparator)];
        concat.evoked_time     = [concat.evoked_time, evoked_time,     nan(1, NaNseparator)];
        
        %         % somehow needed for (not) labelling not existing alignments
        %         if ~all(isnan(tfr_time))
        %             states_valid=[states_valid e];
        %         end
    end
    
    tfr_events = ecg_bna_build_plot_time_events(cfg, con_data, NaNseparator);
    evoked_events = tfr_events;
    
    %% POW and ITPC
    toplot={real(concat.pow),real(concat.itpc),real(concat.powbp),real(concat.itpcbp),0,real(concat.pha)};
    sigplot = {concat.pow_sgnf, concat.itpc_sgnf,concat.powbp_sgnf,concat.itpcbp_sgnf};
    for sp=1:2 % frequency spectra
        sph(sp)=subplot(nrows, ncolumns, sp);
        ecg_bna_plot_tfr_image_with_gaps(gca, toplot{sp});
        set(gca,'YDir','normal');
        hold on;
        % calculate the significance here:
        ecg_bna_plot_significance_tfr(gca, sigplot{sp});
        
        collim{sp} = local_merge_collim(collim{sp}, ecg_bna_tfr_collim(toplot{sp}));
        
        ecg_bna_apply_event_time_axis('tfr_frequency', gca, concat.freq, cfg.lfp.frequency_bands, tfr_events);
        set(gca, 'xlim', [0 tfr_events.ticksamples(end)] + 0.5);
        ylabel('Frequency (Hz)');
        title(plot_names{sp},'Interpreter', 'none', 'fontsize',8);
    end
    
    %% Bandpassed POW and ITPC
    bp_ylm = cell(1, 4);
    bp_stp = nan(1, 4);
    bp_nbands = nan(1, 4);
    bp_legend_h = cell(1, 4);
    bp_legend_lab = strcat(num2str(round(cfg.lfp.frequency_bands(:,1))), '-', ...
        num2str(round(cfg.lfp.frequency_bands(:,2))), ' Hz');
    for sp=3:4
        sph(sp)=subplot(nrows, ncolumns, sp);
        hold on;
        bp_data = squeeze(toplot{sp});
        n_bands = size(bp_data, 1);
        n_time = size(bp_data, 2);
        x = repmat(1:n_time, n_bands, 1);
        set(gca, 'ColorOrder', cool(n_bands));
        hBand = plot(x', bp_data', 'linewidth', 1);
        bp_legend_h{sp} = hBand(:);
        xlabel('Time(s)');
        ylabel(site_line_ylabel(sp, PlotMethod));

        ylm = get(gca, 'Ylim');
        stp = diff(ylm) / 50;  % vertical slot per band for significance ticks (below traces)
        ylm(1) = ylm(1) - n_bands * stp;
        set(gca, 'Ylim', ylm);
        bp_ylm{sp} = ylm;
        bp_stp(sp) = stp;
        bp_nbands(sp) = n_bands;
        title(plot_names{sp}, 'Interpreter', 'none', 'fontsize', 8);
        set(gca, 'xlim', [0 tfr_events.ticksamples(end)] + 0.5);
    end
    
    %% Phase
    sp=6; % frequency spectra
    sph(sp)=subplot(nrows, ncolumns, sp);
    ecg_bna_plot_tfr_image_with_gaps(gca, toplot{sp});
    set(gca,'YDir','normal');
    hold on;
    
    collim{sp} = local_merge_collim(collim{sp}, ecg_bna_tfr_collim(toplot{sp}));
    
    ecg_bna_apply_event_time_axis('tfr_frequency', gca, concat.freq, cfg.lfp.frequency_bands, tfr_events);
    set(gca, 'xlim', [0 tfr_events.ticksamples(end)] + 0.5);
    ylabel('Frequency (Hz)');
    title(plot_names{sp},'Interpreter', 'none', 'fontsize',8);
    
    
    %% Evoked LFP
    sp=5;
    sph(sp)=subplot(nrows, ncolumns, sp);
    hold on;
    lineprops = local_condition_lineprops(cfg, con, cn);
    ecg_bna_shaded_error_concat(gca, concat.evoked, concat.evoked_std, tfr_events, lineprops);
    xlabel('Time(s)'); ylabel(site_line_ylabel('lfp_evoked', PlotMethod));
    title(plot_names{sp}, 'Interpreter', 'none', 'fontsize', 8);

    evoked_ylm = ecg_bna_plot_ylim_sig_margin(get(gca, 'Ylim'), 2);
    set(gca, 'Ylim', evoked_ylm);
    evoked_stp = diff(evoked_ylm) / 10;
    set(gca, 'xlim', [0 tfr_events.ticksamples(end)] + 0.5);
    
    %% Colormaps; eastoutside colorbar on every panel (hidden on line plots) => matched x-axis width.
    % Condition-comparison fields live under data.(con) with con ~= 'condition'.
    if strcmp(con, 'condition')
        climPlotMethod = PlotMethod;
    else
        climPlotMethod = 'normalized';
    end
    clim_pow = ecg_bna_tfr_clim_aggregate('pow', collim{1}, 'Style', 'site', 'PlotMethod', climPlotMethod);
    clim_itpc = ecg_bna_tfr_clim_aggregate('itpc', collim{2}, 'Style', 'site', 'PlotMethod', climPlotMethod);
    clim_pha = ecg_bna_tfr_clim_aggregate('pow', collim{6}, 'Style', 'site', 'PlotMethod', climPlotMethod);
    cb_titles = cell(1, 6);
    cb_titles{1} = plot_tfr_colorbar_title('pow', PlotMethod, cfg);
    cb_titles{2} = plot_tfr_colorbar_title('itpc', PlotMethod, cfg);
    cb_titles{6} = plot_tfr_colorbar_title('pha', PlotMethod, cfg);
    for sp = 1:6
        ax = sph(sp);
        axes(ax); %#ok<LAXES>
        switch sp
            case 1
                ecg_bna_apply_tfr_colormap(ax, 'pow', clim_pow, 'Style', 'site', 'PlotMethod', climPlotMethod);
            case 2
                ecg_bna_apply_tfr_colormap(ax, 'itpc', clim_itpc, 'Style', 'site', 'PlotMethod', climPlotMethod);
            case 6
                if strcmp(climPlotMethod, 'normalized')
                    ecg_bna_apply_tfr_colormap(ax, 'pow', clim_pha, 'Style', 'site', 'PlotMethod', climPlotMethod);
                else
                    ecg_bna_apply_phase_colormap(ax, varargin{:});
                end
        end
        site_panel_colorbar(ax, ismember(sp, [1, 2, 6]), cb_titles{sp});
    end

    tfr_ylm = [0.5, numel(concat.freq) + 0.5];
    for sp = [1, 2, 6]
        ecg_bna_apply_event_time_axis(sph(sp), tfr_events, tfr_ylm, diff(tfr_ylm) / 8);
    end
    for sp = 3:4
        ecg_bna_apply_event_time_axis(sph(sp), evoked_events, bp_ylm{sp}, bp_stp(sp));
        if ~isempty(bp_legend_h{sp})
            legend(sph(sp), bp_legend_h{sp}, bp_legend_lab, 'fontsize', 3);
        end
    end
    ecg_bna_apply_event_time_axis(sph(5), evoked_events, evoked_ylm, evoked_stp);
    for sp = 3:4
        plot_site_bp_significance(sph(sp), sigplot{sp}, bp_nbands(sp), bp_stp(sp), show_sig);
    end
    plot_site_evoked_significance(sph(5), concat.evoked_sgnf, show_sig);

    [plottitle, file_label] = site_figure_title(data, con, cn, cfg, PlotMethod, con_data);
    results_file = fullfile(results_folder, [data.site_ID '_' file_label ' ' PlotMethod]);
    if strcmp(PlotMethod,'normalized')
        sgtitle([plottitle   ' (' cfg.lfp.normalization ')'], 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
    else
        sgtitle(plottitle, 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
    end
    
    
    wanted_size=[50 30];
    set(h, 'Paperunits','centimeters','PaperSize', wanted_size,'PaperPositionMode', 'manual','PaperPosition', [0 0 wanted_size])
    
    exportgraphics(h, [results_file '.pdf'], 'ContentType', 'vector'); %% how come this does not export most plots ??
end
end


function title_str = plot_tfr_colorbar_title(measure, plot_method, cfg)
measure = lower(measure);
if strcmp(measure, 'pow')
    P = 'P';
elseif strcmp(measure, 'itpc')
    P = 'ITPC';
elseif strcmp(measure, 'pha')
    P = 'Phase';
else
    P = upper(measure);
end
plot_method = lower(plot_method);
if strcmp(plot_method, 'normalized')
    switch cfg.lfp.normalization
        case 'zscore'
            title_str = ['(' P ' - \mu) / std'];
        case 'division'
            title_str = [P ' / \mu'];
        case 'subtraction'
            title_str = [P ' - \mu'];
        case 'relchange'
            title_str = ['(' P ' - \mu) / \mu'];
        otherwise
            title_str = P;
    end
elseif strcmp(plot_method, 'surrogate')
    if strcmp(measure, 'pow')
        title_str = 'Surrogate power (\muV^2)';
    elseif strcmp(measure, 'itpc')
        title_str = 'Surrogate ITPC';
    else
        title_str = 'Surrogate phase (rad)';
    end
else
    if strcmp(measure, 'pow')
        title_str = 'Power (\muV^2)';
    elseif strcmp(measure, 'itpc')
        title_str = 'ITPC';
    else
        title_str = 'Phase (rad)';
    end
end
end

function ylab = site_line_ylabel(which, plot_method)
% Axis labels for per-site line panels (µV / µV^2 from cfg.lfp.volt_to_microvolt).
plot_method = lower(plot_method);
is_norm = strcmp(plot_method, 'normalized');
switch lower(which)
    case 'lfp_evoked'
        ylab = 'LFP (\muV)';
    case {3, 'pow_bp', 'pow'}
        ylab = 'Power (\muV^2)';
    case {4, 'itpc_bp', 'itpc'}
        ylab = 'ITPC';
    case 'mua'
        ylab = 'MUA';
    otherwise
        ylab = '';
end
if is_norm
    ylab = [ylab, ' (normalized)']; %#ok<AGROW>
end
end

function lim = local_merge_collim(existing, lim)
if isempty(existing)
    lim = lim;
else
    lim = [min(existing(1), lim(1)), max(existing(2), lim(2))];
end
end

function smoothed = smooth_bp(input, gaussian_kernel, half_win)
% Smooth bandpassed / evoked traces [n_rows x n_time].

concat_input = cat(2, input(:, half_win:-1:1), input, input(:, end:-1:end-half_win+1));
[n1, n2] = size(concat_input);
jnk = zeros(n1, n2, 'like', input);
for m = 1:n1
    jnk(m, :) = conv(concat_input(m, :), gaussian_kernel, 'same');
end
smoothed = jnk(:, half_win + 1:end - half_win);

end




function plots_per_mua_site( data, con, cfg, PlotMethod,varargin )

show_sig = plot_method_show_sig(cfg, PlotMethod);

% number of subplots required
plot_names={'MUA'};
results_folder=cfg.fldr.([cfg.to_trigger '_sites']);
NaNseparator = round(100 / 25);

%% Smoothing Kernel here:
%win = 1:cfg.mua.smoothWin; win=win-(numel(win)+1)/2;
win = 1:cfg.lfp.smoothWin; win=win-(numel(win)+1)/2;


half_win = ceil(size(win,2)/2)-1;
gaussian_kernel=normpdf(win,0,numel(win)/6);
gaussian_kernel=gaussian_kernel/sum(gaussian_kernel);

%% loop through conditions
for cn= 1:numel(data.(con))
    if isempty(fieldnames(data.(con)(cn))) || isempty(data.(con)(cn).event) % &&~isempty([sites_data(i).(con)(cn).event.mua])
        continue
    end    
    % this here is eventually indicating number of triggers for each alignment
    con_data=data.(con)(cn).event;
    
    % create figure
    h = figure('units','normalized','position',[0 0 1 1]);
    
%    states_valid=[];
    collim{1}=[];
    collim{2}=[];
    collim{6}=[];
    
    % concatenate tfs for different state windows for plotting
    concat.mua = [];
    concat.mua_sgnf = [];
    concat.mua_time = [];
    concat.mua_std = [];
    
    for e = 1:numel(cfg.WINDOWS)
        if show_sig
            mua_sgnf = con_data(e).significance.evoked;
        else
            mua_sgnf = zeros(size(con_data(e).significance.evoked), 'like', con_data(e).significance.evoked);
        end
        mua_mean        =con_data(e).(PlotMethod).evoked.mean;
        mua_std         =con_data(e).(PlotMethod).evoked.std;
        
        %% smooth here !
        mua_mean    =smooth_mua_bp(mua_mean,    gaussian_kernel,half_win);
        mua_std     =smooth_mua_bp(mua_std,     gaussian_kernel,half_win);
        
        % concatenate across events with a NaN separation in between
        concat.mua          = ecg_bna_cat_event_dim2(concat.mua, mua_mean, NaNseparator);
        concat.mua_std      = ecg_bna_cat_event_dim2(concat.mua_std, mua_std, NaNseparator);
        concat.mua_sgnf     = ecg_bna_cat_event_dim2(concat.mua_sgnf, mua_sgnf, NaNseparator);
    end
    
    mua_events = ecg_bna_build_plot_time_events(cfg, con_data, NaNseparator);
    
    %% Evoked MUA (mean +/- std for every PlotMethod)
    hold on;
    lineprops = local_condition_lineprops(cfg, con, cn);
    ecg_bna_shaded_error_concat(gca, concat.mua, concat.mua_std, mua_events, lineprops);
    xlabel('Time(s)'); ylabel(site_line_ylabel('mua', PlotMethod));
    title(plot_names{1},'Interpreter', 'none', 'fontsize',8);
    
    evoked_ylm = ecg_bna_plot_ylim_sig_margin(get(gca, 'Ylim'), 2);
    set(gca, 'Ylim', evoked_ylm);
    evoked_stp = diff(evoked_ylm) / 10;
    ecg_bna_apply_event_time_axis(gca, mua_events, evoked_ylm, evoked_stp);
    plot_site_evoked_significance(gca, concat.mua_sgnf, show_sig);
    axis square
    [plottitle, file_label] = site_figure_title(data, con, cn, cfg, PlotMethod, con_data);
    results_file = fullfile(results_folder, [data.site_ID '_' file_label ' ' PlotMethod]);
    if strcmp(PlotMethod,'normalized')
        sgtitle([plottitle ' ' PlotMethod ' (' cfg.lfp.normalization ')'], 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
        else
        sgtitle([plottitle ' ' PlotMethod], 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
    end
    
    
    wanted_size=[50 30];
    set(h, 'Paperunits','centimeters','PaperSize', wanted_size,'PaperPositionMode', 'manual','PaperPosition', [0 0 wanted_size])
    
    exportgraphics(h, [results_file '.pdf'], 'ContentType', 'vector'); 
end
end


function [plottitle, file_label] = site_figure_title(data, con, cn, cfg, plot_method, con_data)
label = data.(con)(cn).label;
file_label = matlab.lang.makeValidName(label, 'ReplacementStyle', 'underscore');
prefix = [data.site_ID ' - ' data.target ' | ' label];

if strcmp(con, 'condition')
    R = [con_data(:).observed];
    R = [R(:).ntriggers];
    S = [con_data(:).surrogate];
    S = [S(:).ntriggers];
    obs_str = strjoin(arrayfun(@num2str, R(:).', 'UniformOutput', false), '/');
    sur_str = strjoin(arrayfun(@num2str, S(:).', 'UniformOutput', false), '/');
    if strcmp(cfg.to_trigger, 'MUA')
        plottitle = [prefix ' | ' plot_method ', ' num2str(cfg.lfp.n_permutations) ...
            ' shuffles, ntriggers: ' obs_str ' observed, ' sur_str ' surrogate'];
    else
        plottitle = [prefix ' | ' plot_method ', ' num2str(cfg.lfp.n_permutations) ...
            ' surrogates, ntriggers observed: ' obs_str ', surrogate: ' sur_str];
    end
else
    Obs = [con_data(:).observed];
    if isfield(Obs, 'n_group_a')
        na = [Obs.n_group_a];
        nb = [Obs.n_group_b];
        trig_str = sprintf('groupA=%s, groupB=%s', ...
            strjoin(arrayfun(@num2str, na(:).', 'UniformOutput', false), '/'), ...
            strjoin(arrayfun(@num2str, nb(:).', 'UniformOutput', false), '/'));
    else
        trig_str = 'pooled groups (recompute site for per-group counts)';
    end
    plottitle = [prefix ' | ' plot_method ' contrast | triggers/event: ' trig_str];
end
end

function plot_site_evoked_significance(ax, sig_vec, show_sig)
if ~show_sig
    return;
end
ecg_bna_plot_significance_evoked(ax, sig_vec);
end

function plot_site_bp_significance(ax, sig_map, n_bands, stp, show_sig)
if ~show_sig
    return;
end
ecg_bna_plot_significance_bp(ax, sig_map, n_bands, stp);
end

function site_panel_colorbar(ax, show_labels, title_str)
% Same eastoutside slot on every axes; visible only on TFR / phase panels.
cb = colorbar(ax, 'eastoutside');
if show_labels && ~isempty(title_str)
    set(get(cb, 'title'), 'string', title_str, 'fontsize', 8);
else
    set(cb, 'Visible', 'off');
end
end

function tf = plot_method_show_sig(cfg, plot_method)
sig_on = cfg.plot.sig_overlay_on;
if ischar(sig_on)
    tf = strcmp(plot_method, sig_on);
else
    tf = ismember(plot_method, sig_on);
end
end

function lineprops = local_condition_lineprops(cfg, con, cn)
% One line color per condition (all alignments); contrasts use neutral gray.
if strcmp(con, 'condition') && cn >= 1 && cn <= numel(cfg.CONDITIONS)
    rgb = cfg.CONDITIONS(cn).color;
else
    rgb = [51, 51, 51];
end
if max(rgb) > 1
    rgb = rgb / 255;
end
lineprops = {'Color', rgb};
end

function smoothed=smooth_mua_bp(input,gaussian_kernel,half_win)
input = input(:).'; % 1 x T (compare diffs often arrive as T x 1 after squeeze)
concat_input = cat(2,(input(half_win:-1:1)),input);
concat_input = cat(2,concat_input, input(end:-1:end-half_win+1));
jnk= conv(concat_input,gaussian_kernel,'same');
clear concat_powbp
smoothed = jnk(half_win+1:end-half_win);
end


