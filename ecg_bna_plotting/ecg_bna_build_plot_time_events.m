function events = ecg_bna_build_plot_time_events(cfg, con_data_or_concat_time, nan_separator)
%ECG_BNA_BUILD_PLOT_TIME_EVENTS  Concat plot x-axis: continuous τ → column x.
%   Ticks from cfg.WINDOWS t_start_s / 0 / t_end_s; onset at τ = 0.

if isnumeric(con_data_or_concat_time)
    con_data = local_con_data_from_concat_time(cfg, con_data_or_concat_time);
else
    con_data = con_data_or_concat_time;
end

events = struct('onset', [], 'name', {{}}, 'ticksamples', [], ...
    'ticks', [], 'startsamples', [], 'endsamples', [], 'xlim_hi', 0.5);

offset = 0;
for e = 1:numel(con_data)
    tfr_time = tfr_time_row(con_data(e).tfr_time);
    n_time = numel(tfr_time);
    if n_time == 0
        continue;
    end

    wi = e;
    if isfield(con_data(e), 'event_name') && ~isempty(con_data(e).event_name)
        ev_name = con_data(e).event_name;
        if isfield(cfg, 'WINDOWS') && ~isempty(cfg.WINDOWS)
            ix = find(strcmp({cfg.WINDOWS.name}, ev_name), 1);
            if ~isempty(ix), wi = ix; end
        end
    elseif isfield(cfg, 'WINDOWS') && numel(cfg.WINDOWS) >= e
        ev_name = cfg.WINDOWS(e).name;
    else
        ev_name = sprintf('event_%d', e);
    end

    dt = median(diff(tfr_time));
    if ~isfinite(dt) || dt <= 0, dt = 1; end
    t0 = tfr_time(1);
    if isfield(cfg, 'WINDOWS') && numel(cfg.WINDOWS) >= wi
        tick_t = [cfg.WINDOWS(wi).t_start_s, 0, cfg.WINDOWS(wi).t_end_s];
    else
        tick_t = [t0, 0, tfr_time(end)];
    end

    seg_end = offset + n_time;
    x_of = @(tau) offset + (tau - t0) / dt + 0.5;

    events.onset(end + 1) = x_of(0); %#ok<AGROW>
    events.name{end + 1} = ev_name; %#ok<AGROW>
    events.startsamples(end + 1) = offset + 1; %#ok<AGROW>
    events.endsamples(end + 1) = seg_end; %#ok<AGROW>
    events.ticksamples = [events.ticksamples, x_of(tick_t)]; %#ok<AGROW>
    events.ticks = [events.ticks, tick_t]; %#ok<AGROW>
    events.xlim_hi = seg_end + 0.5;
    offset = seg_end + nan_separator;
end
end

function t = tfr_time_row(t)
t = t(:)';
t = t(isfinite(t));
end

function con_data = local_con_data_from_concat_time(cfg, concat_time)
concat_time = concat_time(:)';
is_data = isfinite(concat_time);
edges = diff([0, is_data, 0]);
starts = find(edges == 1);
ends = find(edges == -1) - 1;
con_data = struct('tfr_time', {}, 'event_name', {});
for k = 1:numel(starts)
    con_data(k).tfr_time = concat_time(starts(k):ends(k));
    wi = min(k, numel(cfg.WINDOWS));
    con_data(k).event_name = cfg.WINDOWS(wi).name;
end
end