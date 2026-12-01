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
        c1 = cfg.lfp.compare_conditions{ncomp}(1);
        c2 = cfg.lfp.compare_conditions{ncomp}(2);
        if all(conditions_valid([c1, c2]))
            cond = [trig.condition(c1).label, '_', trig.condition(c2).label];
            switch cfg.to_trigger
                case 'LFP'
                    plots_per_site(trig, cond, cfg, 'normalized');
                case 'MUA'
                    plots_per_mua_site(trig, cond, cfg, 'normalized');
            end
        end
    end
end

methods = {'observed', 'surrogate', 'normalized'};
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


results_folder=[cfg.fldr.([cfg.to_trigger '_sites']) filesep];
% bin width in seconds (new pipeline has no cfg.ts_original)
if isfield(cfg, 'ts_original') && ~isempty(cfg.ts_original)
    bin_ts = max(1, round(cfg.lfp.timestep / cfg.ts_original));
    bin_s = bin_ts * cfg.ts_original;
else
    bin_s = cfg.lfp.timestep;
end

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
        pow_sgnf        =con_data(e).significance.pow;
        itpc_sgnf       =con_data(e).significance.itpc;
        itpcbp_sgnf     =con_data(e).significance.itpcbp;
        powbp_sgnf      =con_data(e).significance.powbp;
        evoked_sgnf     =con_data(e).significance.evoked;
        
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
    
    tfr_events = build_plot_time_events(cfg, con_data, NaNseparator, bin_s);
    evoked_events = tfr_events;
    
    %% POW and ITPC
    toplot={real(concat.pow),real(concat.itpc),real(concat.powbp),real(concat.itpcbp),0,real(concat.pha)};
    sigplot = {concat.pow_sgnf, concat.itpc_sgnf,concat.powbp_sgnf,concat.itpcbp_sgnf};
    for sp=1:2 % frequency spectra
        sph(sp)=subplot(nrows, ncolumns, sp);
        plot_tfr_image_with_gaps(1:size(toplot{sp},2), 1:size(toplot{sp},1), toplot{sp});
        set(gca,'YDir','normal');
        hold on;
        % calculate the significance here:
        significance = double(sigplot{sp});
        % plotting a contour around the significant parts:
        ecg_bna_draw_outlines(significance==1,'r')
        ecg_bna_draw_outlines(significance==-1,'b')
        
        nonnan=toplot{sp};nonnan(isnan(nonnan))=[];
        collim{sp}=[min([collim{sp}(:); nonnan(:)]) max([collim{sp}(:); nonnan(:)])];
        
        % horizontal lines to separate frequency bands
        fbandstart = unique(cfg.lfp.frequency_bands(:))';
        fbandstart(fbandstart<min(cfg.lfp.foi))=[];
        fbandstart_idx = zeros(size(fbandstart));
        for f = fbandstart
            f_idx = find(abs(concat.freq - f) == min(abs(concat.freq - f)), 1, 'first');
            line([tfr_events.startsamples' tfr_events.endsamples']-1/2, [f_idx f_idx], 'color', 'k', 'linestyle', '--');
            fbandstart_idx(fbandstart == f) = f_idx;
        end
        
        set(gca,'TickDir','out')
        set(gca, 'ytick', fbandstart_idx);
        set(gca, 'yticklabel', fbandstart);
        % add 0.5 at end since the time value is the center of the bin
        % add 0 at beginning to make x-axis visible
        set(gca, 'ylim', [0.5,numel(concat.freq) + 0.5]);
        
        set(gca, 'xlim', [0 tfr_events.ticksamples(end)] + 0.5);
        ylabel('Frequency (Hz)');
        title(plot_names{sp},'Interpreter', 'none', 'fontsize',8);
    end
    
    %% Bandpassed POW and ITPC
    bp_ylm = cell(1, 4);
    bp_stp = nan(1, 4);
    for sp=3:4
        sph(sp)=subplot(nrows, ncolumns, sp);
        hold on;
        bp_data = squeeze(toplot{sp});
        n_bands = size(bp_data, 1);
        n_time = size(bp_data, 2);
        x = repmat(1:n_time, n_bands, 1);
        set(gca, 'ColorOrder', cool(n_bands));
        plot(x', bp_data', 'linewidth', 1);
        xlabel('Time(s)');
        if sp == 3
            ylabel('Power (W)');
        else
            ylabel('ITPC');
        end

        ylm = get(gca, 'Ylim');
        stp = (ylm(2) - ylm(1)) / 100;
        significance = double(sigplot{sp});
        significance(significance == 0) = NaN;
        multiplicator = ylm(1) + (1:n_bands)' * (-stp);
        significance = significance .* repmat(multiplicator, 1, n_time);
        plot(x', significance', 'linewidth', 3);

        ylm(1) = ylm(1) - n_bands * stp;
        set(gca, 'Ylim', ylm);
        bp_ylm{sp} = ylm;
        bp_stp(sp) = stp;

        legend({strcat(num2str(round(cfg.lfp.frequency_bands(:,1))), '-', ...
            num2str(round(cfg.lfp.frequency_bands(:,2))), ' Hz')}, 'fontsize', 3);
        title(plot_names{sp}, 'Interpreter', 'none', 'fontsize', 8);
        set(gca, 'xlim', [0 tfr_events.ticksamples(end)] + 0.5);
    end
    
    %% Phase
    sp=6; % frequency spectra
    sph(sp)=subplot(nrows, ncolumns, sp);
    plot_tfr_image_with_gaps(1:size(toplot{sp},2), 1:size(toplot{sp},1), toplot{sp});
    set(gca,'YDir','normal');
    hold on;
    
    nonnan=toplot{sp};nonnan(isnan(nonnan))=[];
    collim{sp}=[min([collim{sp}(:); nonnan(:)]) max([collim{sp}(:); nonnan(:)])];
    
    % horizontal lines to separate frequency bands
    fbandstart = unique(cfg.lfp.frequency_bands(:))';
    fbandstart(fbandstart<min(cfg.lfp.foi))=[];
    fbandstart_idx = zeros(size(fbandstart));
    for f = fbandstart
        f_idx = find(abs(concat.freq - f) == min(abs(concat.freq - f)), 1, 'first');
        line([tfr_events.startsamples' tfr_events.endsamples']-1/2, [f_idx f_idx], 'color', 'k', 'linestyle', '--');
        fbandstart_idx(fbandstart == f) = f_idx;
    end
    
    set(gca,'TickDir','out')
    set(gca, 'ytick', fbandstart_idx);
    set(gca, 'yticklabel', fbandstart);
    % add 0.5 at end since the time value is the center of the bin
    % add 0 at beginning to make x-axis visible
    set(gca, 'ylim', [0.5,numel(concat.freq) + 0.5]);
    
    set(gca, 'xlim', [0 tfr_events.ticksamples(end)] + 0.5);
    ylabel('Frequency (Hz)');
    title(plot_names{sp},'Interpreter', 'none', 'fontsize',8);
    
    
    %% Evoked LFP
    sp=5;
    sph(sp)=subplot(nrows, ncolumns, sp);
    hold on;
    lineprops = {};
    shadedErrorBar(1:size(concat.evoked, 2), concat.evoked, concat.evoked_std, lineprops, 1);
    xlabel('Time(s)'); ylabel('Voltage (V)');
    title(plot_names{sp}, 'Interpreter', 'none', 'fontsize', 8);

    ylm = get(gca,'Ylim');
    significance = double(concat.evoked_sgnf);
    signeg = significance;
    sigpos = significance;
    signeg(signeg ~= -1) = NaN;
    sigpos(sigpos ~= 1) = NaN;
    signeg = abs(signeg) .* ylm(1);
    sigpos = abs(sigpos) .* ylm(1) + diff(ylm) / 40;
    plot(1:numel(signeg), signeg', 'b', 'linewidth', 3);
    plot(1:numel(sigpos), sigpos', 'r', 'linewidth', 3);
    evoked_ylm = get(gca, 'Ylim');
    evoked_stp = diff(evoked_ylm) / 10;
    set(gca, 'xlim', [0 tfr_events.ticksamples(end)] + 0.5);
    
    %% format spectra colors
    for sp=1:6
        subplot(sph(sp));
        switch sp
            case 1
                apply_summary_tfr_colormap(gca, 'pow', collim{sp});
            case 2
                apply_summary_tfr_colormap(gca, 'itpc', collim{sp});
            case 6
                apply_phase_colormap(gca, collim{sp}, varargin);
            otherwise
               % set(gca, 'CLim', real(collim{sp}));
        end

        cb = colorbar('EastOutside');
        if ismember(sp, [1, 2, 6])
            set(get(cb, 'title'), 'string', plot_colorbar_title(sp, PlotMethod, cfg), ...
                'fontsize', 8);
        else
            set(cb, 'Visible', 'off');
        end
    end

    tfr_ylm = [0.5, numel(concat.freq) + 0.5];
    for sp = [1, 2, 6]
        apply_event_time_axis(sph(sp), tfr_events, tfr_ylm, 8);
    end
    for sp = 3:4
        apply_event_time_axis(sph(sp), evoked_events, bp_ylm{sp}, bp_stp(sp));
    end
    apply_event_time_axis(sph(5), evoked_events, evoked_ylm, evoked_stp);
    
    
    %% plot title...
    R=[con_data(:).observed];R=[R(:).ntriggers];
    S=[con_data(:).surrogate];S=[S(:).ntriggers];
    
    observedtriggers=[num2str(R') repmat('/',size(R'))]';observedtriggers=observedtriggers(:)';observedtriggers=strrep(observedtriggers,' ','');
    surrogatetriggers=[num2str(S') repmat('/',size(S'))]';surrogatetriggers=surrogatetriggers(:)';surrogatetriggers=strrep(surrogatetriggers,' ','');
    plottitle = [data.site_ID ' - ' data.target ' ' data.(con)(cn).label ' ' PlotMethod ', ' num2str(cfg.lfp.n_permutations) ' surrogates, ntriggers observed: ' observedtriggers ',surrogate: ' surrogatetriggers];
    
    results_file = fullfile(results_folder, [data.site_ID '_' data.(con)(cn).label ' ' PlotMethod]);
    if strcmp(PlotMethod,'normalized')
        sgtitle([plottitle   ' (' cfg.lfp.normalization ')'], 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
    else
        sgtitle(plottitle, 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
    end
    
    
    wanted_size=[50 30];
    set(h, 'Paperunits','centimeters','PaperSize', wanted_size,'PaperPositionMode', 'manual','PaperPosition', [0 0 wanted_size])
    
    export_fig(h, results_file, '-pdf'); %% how come this does not export most plots ??
end
end


function h = plot_tfr_image_with_gaps(x, y, cdata)
% Render NaN gap columns as black.

h = image(x, y, cdata, 'CDataMapping', 'scaled');
set(gca, 'Color', [0 0 0]);
set(h, 'AlphaData', ~isnan(cdata));

end


function apply_phase_colormap(ax, collim_data, args)
% Cyclic [-pi, pi]: red at +/-pi, green at 0; neg via yellow, pos via blue.

if nargin > 2 && ~isempty(args) && ~isempty(args{1})
    colormap(ax, args{1});
else
    colormap(ax, cyclic_phase_colormap());
end

set(ax, 'CLim', [-pi, pi]);

end


function cm = cyclic_phase_colormap(n)
%CYCLIC_PHASE_COLORMAP  [-pi, pi]: red (wrap) -> yellow/green (neg) | blue (pos).

if nargin < 1
    n = 256;
end

u = linspace(-1, 1, n)';  % phase / pi
red    = [1.00, 0.00, 0.00];
green  = [0.00, 0.75, 0.00];
yellow = [1.00, 1.00, 0.00];
blue   = [0.00, 0.00, 1.00];

cm = zeros(n, 3);

neg = u <= 0;
t = (u(neg) + 1);
half = t <= 0.5;
s = t(half) * 2;
idx_neg = find(neg);
cm(idx_neg(half), :) = bsxfun(@times,red,(1 - s)) + bsxfun(@times,yellow,(s));
cm(idx_neg(~half), :) = bsxfun(@times,yellow,(1 - s)) + bsxfun(@times,green,(s));

pos = u > 0;
t = u(pos);
half = t <= 0.5;
s = t(half) * 2;
idx_pos = find(pos);
cm(idx_pos(half), :) = bsxfun(@times,green,(1 - s)) + bsxfun(@times,blue,(s));
s = (t(~half) - 0.5) * 2;
cm(idx_pos(~half), :) = bsxfun(@times,blue,(1 - s)) + bsxfun(@times,red,(s));

cm(1, :) = red;
cm(end, :) = red;

end


function apply_event_time_axis(ax, events, ylm, stp)
% Event-relative x labels (start, 0, end) and vertical markers at time 0.

axes(ax);
hold(ax, 'on');

for ei = 1:numel(events.onset)
    so = events.onset(ei);
    line([so so], ylm, 'color', 'k');
    event_name = strrep(events.name{ei}, '_', ' ');
    text(so + 1, ylm(1) + stp, event_name, 'fontsize', 8, 'fontweight', 'bold');
end

set(ax, 'xtick', events.ticksamples);
tick_labels = arrayfun(@(x) sprintf('%.2f', x), events.ticks, 'UniformOutput', false);
set(ax, 'xticklabel', tick_labels, 'fontsize', 6);
set(ax, 'xlim', [0, events.ticksamples(end)] + 0.5);

end


function events = build_plot_time_events(cfg, con_data, NaNseparator, bin_s)
% Three x-ticks per event panel: window start, 0, window end (seconds rel. event).

events = struct();
events.onset = [];
events.name = cell(1, numel(con_data));
events.ticksamples = [];
events.ticks = [];
events.startsamples = [];
events.endsamples = [];

offset = 0;
for e = 1:numel(con_data)
    n_time = numel(con_data(e).tfr_time);
    if isfield(cfg, 'WINDOWS') && numel(cfg.WINDOWS) >= e
        t_start = cfg.WINDOWS(e).t_start_s;
        t_end = cfg.WINDOWS(e).t_end_s;
    else
        t_start = con_data(e).tfr_time(1);
        t_end = con_data(e).tfr_time(end);
    end

    % prefer actual 0-crossing in time vector when present
    onset_local = find(con_data(e).tfr_time <= 0, 1, 'last');
    if isempty(onset_local)
        onset_local = round(-t_start / bin_s) + 1;
    end
    onset_local = min(max(onset_local, 1), n_time);

    seg_start = offset + 1;
    seg_onset = offset + onset_local;
    seg_end = offset + n_time;

    events.onset(end + 1) = seg_onset; %#ok<AGROW>
    events.name{e} = con_data(e).event_name;
    events.startsamples(end + 1) = seg_start; %#ok<AGROW>
    events.endsamples(end + 1) = seg_end; %#ok<AGROW>

    events.ticksamples = [events.ticksamples, seg_start, seg_onset, seg_end]; %#ok<AGROW>
    events.ticks = [events.ticks, t_start, 0, t_end]; %#ok<AGROW>

    offset = offset + n_time + NaNseparator;
end

end


function apply_summary_tfr_colormap(ax, measure, collim_data)
% Diverging red-white-blue for pow; white-blue for itpc (same polarity as red-yellow-blue).

cm = customcolormap_preset('red-white-blue', 256);

if isempty(collim_data)
    collim_data = [0, 1];
end

M = max(abs(collim_data(:)));
if M == 0 || isnan(M)
    M = 1;
end

axes(ax);
switch measure
    case 'pow'
        colormap(ax, cm);
        set(ax, 'CLim', [-M, M]);
    case 'itpc'
        offset = min(127, round(128 / M));
        colormap(ax, cm(max(1, 128 - offset):end, :));
        set(ax, 'CLim', [0, M]);
end

end


function title_str = plot_colorbar_title(sp, PlotMethod, cfg)

labels = struct('pow', 'P', 'itpc', 'ITPC', 'pha', 'Phase');
fields = {'pow', 'itpc', '', '', '', 'pha'};
field = fields{sp};
P = labels.(field);

if strcmp(PlotMethod, 'normalized')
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
elseif strcmp(PlotMethod, 'surrogate')
    switch sp
        case 1
            title_str = 'Surrogate power';
        case 2
            title_str = 'Surrogate ITPC';
        case 6
            title_str = 'Surrogate phase (rad)';
    end
else
    switch sp
        case 1
            title_str = 'Power (W)';
        case 2
            title_str = 'ITPC';
        case 6
            title_str = 'Phase (rad)';
    end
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


% number of subplots required
plot_names={'MUA'};
results_folder=[cfg.fldr.([cfg.to_trigger '_sites']) filesep];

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
    
    ticksamples_mua=[];
    for e = 1:numel(cfg.WINDOWS)
        mua_sgnf        =con_data(e).significance.evoked;
        mua_mean        =con_data(e).(PlotMethod).evoked.mean;
        mua_std         =con_data(e).(PlotMethod).evoked.std;
        mua_time        =con_data(e).time;
        
        onset_s = find(mua_time <= 0, 1, 'last'); % state onset time
        start_s = 1; % state start time
        finish_s = length(mua_time); % start end sample        
        ticksamples_mua=[ticksamples_mua length(concat.mua_time)+[start_s onset_s finish_s]];
        
        %% smooth here !
        mua_mean    =smooth_mua_bp(mua_mean,    gaussian_kernel,half_win);
        mua_std     =smooth_mua_bp(mua_std,     gaussian_kernel,half_win);
        
        % concatenate across events with a NaN separation in between
        NaNseparator=100/25;
        concat.mua          = ecg_bna_cat_event_dim2(concat.mua, mua_mean, NaNseparator);
        concat.mua_std      = ecg_bna_cat_event_dim2(concat.mua_std, mua_std, NaNseparator);
        concat.mua_sgnf     = ecg_bna_cat_event_dim2(concat.mua_sgnf, mua_sgnf, NaNseparator);
        
        concat.mua_time     = [concat.mua_time, mua_time,     nan(1, NaNseparator)];
        
    end
    
    %% plot    
    mua_events.onset        = find(concat.mua_time == 0); 
    mua_events.name         ={con_data.event_name};   
    mua_events.ticksamples  = sort(ticksamples_mua);
    mua_events.ticks        =round(concat.mua_time(mua_events.ticksamples)*100)/100;
        
    
    %% Evoked MUA (mean +/- std for every PlotMethod)
    hold on;
    lineprops = {};
    shadedErrorBar(1:size(concat.mua, 2), concat.mua, concat.mua_std, lineprops, 1);
    xlabel('Time(s)'); ylabel('MUA');
    title(plot_names{1},'Interpreter', 'none', 'fontsize',8);
    
    ylm = get(gca, 'Ylim');
    significance = double(concat.mua_sgnf);
    signeg=significance;
    sigpos=significance;
    signeg(signeg~=-1)=NaN;
    sigpos(sigpos~=1)=NaN;
    signeg=abs(signeg).*ylm(1);
    sigpos=abs(sigpos).*ylm(1)+diff(ylm)/40;    
    
    plot(1:numel(signeg),signeg','b','linewidth',3);
    plot(1:numel(sigpos),sigpos','r','linewidth',3);
    
    add_ticks_and_labels(mua_events,ylm,diff(ylim)/10)
    set(gca, 'xlim', [0 mua_events.ticksamples(end)] + 0.5); %%should be from mua_events 
    axis square
    %% plot title...
    R=[con_data(:).observed];R=[R(:).ntriggers];
    S=[con_data(:).surrogate];S=[S(:).ntriggers];
    
    observedtriggers=[num2str(R') repmat('/',size(R'))]';observedtriggers=observedtriggers(:)';observedtriggers=strrep(observedtriggers,' ','');
    surrogatetriggers=[num2str(S') repmat('/',size(S'))]';surrogatetriggers=surrogatetriggers(:)';surrogatetriggers=strrep(surrogatetriggers,' ','');
    plottitle = [data.site_ID ' - ' data.target ', ' data.(con)(cn).label ', ' num2str(cfg.lfp.n_permutations) ' shuffles, ntriggers:' observedtriggers ' observed, ' surrogatetriggers ' surrogate'];
    
    results_file = fullfile(results_folder, [data.site_ID '_' data.(con)(cn).label ' ' PlotMethod]);
    if strcmp(PlotMethod,'normalized')
        sgtitle([plottitle ' ' PlotMethod ' (' cfg.lfp.normalization ')'], 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
        else
        sgtitle([plottitle ' ' PlotMethod], 'Color', [0 0 0], 'FontSize', 12,'Interpreter', 'none')
    end
    
    
    wanted_size=[50 30];
    set(h, 'Paperunits','centimeters','PaperSize', wanted_size,'PaperPositionMode', 'manual','PaperPosition', [0 0 wanted_size])
    
    export_fig(h, results_file, '-pdf'); 
end
end


function add_ticks_and_labels(events,ylm,stp)
event_onsets    =events.onset;
event_names     =events.name;
event_samples   =events.ticksamples;
state_ticks     =events.ticks;

for so = event_onsets
    line([so so], ylm, 'color', 'k');
    %if isfield(con_data(event_onsets == so), 'event_name') && ~isempty(event_names(event_onsets == so))
    event_name = event_names{event_onsets == so};
    event_name=strrep(event_name,'_',' ');
    text(so+1, ylm(1)+stp, event_name, 'fontsize', 8, 'fontweight', 'bold');
    %end
end

% mark state onsets
set(gca,'xtick',event_samples(~isnan(state_ticks)))
set(gca,'xticklabels', state_ticks(~isnan(state_ticks)), 'fontsize', 6)
% add 0.5 since the time value is the center of the bin
% add 0 at the beginning to make the y-axis visib
end

function smoothed=smooth_mua_bp(input,gaussian_kernel,half_win)
concat_input = cat(2,(input(half_win:-1:1)),input);
concat_input = cat(2,concat_input, input(end:-1:end-half_win+1));
jnk= conv(concat_input,gaussian_kernel,'same');
clear concat_powbp
smoothed = jnk(half_win+1:end-half_win);
end


