function Event = ecg_bna_get_events(cfg, monkey, session, behavior, e)
%ECG_BNA_GET_EVENTS  Event timestamps and jitter intervals for WINDOW e.

eventtype = cfg.WINDOWS(e).type;

%% timestamps relative to block onset !

%% load respective file
switch eventtype
    case {'CAP'}
        out = load(fullfile(cfg.fldr.ECG, monkey, [num2str(session) '_ecg_cap.mat']));
        out_cap = out.out_cap;
        out = out.out;
        nrblockscell = {out.nrblock_combinedFiles};
        oldnames = fieldnames(out_cap);
        newnames = strrep(oldnames, 'B2B', 'R2R');
        idx = find(~strcmpi(newnames, oldnames));
        for n = 1:numel(newnames)
            [out_cap.(newnames{n})] = deal(out_cap.(oldnames{n}));
        end
        for n = 1:numel(idx)
            out_cap = rmfield(out_cap, oldnames{idx(n)});
        end
        out = out_cap;
        [out.nrblock_combinedFiles] = deal(nrblockscell{:});

    case {'Rpeak', 'Rpeak_insp', 'Rpeak_exp', 'Rpeak_lowIBI', 'Rpeak_highIBI'} %% why load it several times ... not that it matters right now
        out = load(fullfile(cfg.fldr.ECG, monkey, [num2str(session) '_ecg_cap.mat']));
        out = out.out;
end


Event.valid_ts = [];
Event.ts = [];
Event.intervals = [];
Event.blocks = [];
Event.interval_starts = [];
Event.interval_ends = [];
switch eventtype
    case {'Rpeak', 'Rpeak_insp', 'Rpeak_exp', 'CAP', 'Rpeak_lowIBI', 'Rpeak_highIBI'}
        for b = 1:numel(out)

            % adjustment for isnp/exp/ median split
            th = median(out(b).R2R_valid); %% eventually I will replace this with per session threshold values
            IBIs = diff(out(b).Rpeak_t);
            valid_interval = out(b).idx_valid_R2R_consec;
            if strcmp(eventtype, 'Rpeak_insp')
                valid_interval = intersect(find(out(b).is_RR_insp), valid_interval);
            elseif strcmp(eventtype, 'Rpeak_exp')
                valid_interval = intersect(find(out(b).is_RR_exp), valid_interval);
            elseif strcmp(eventtype, 'Rpeak_highIBI')
                valid_interval = intersect(find(IBIs(1:end - 1) >= th & IBIs(2:end) >= th), valid_interval);
            elseif strcmp(eventtype, 'Rpeak_lowIBI')
                valid_interval = intersect(find(IBIs(1:end - 1) <= th & IBIs(2:end) <= th), valid_interval);
            end

            [~, consecutive_idx] = ismember(out(b).R2R_t(valid_interval), out(b).Rpeak_t); % indexing of consecutive_idx corrsponds to out(b).R2R_t
            valid_idx = consecutive_idx - 1;
            intervals = out(b).R2R_valid(valid_interval);

            if isempty(valid_idx) %isempty(block) || isempty(out(b).Rpeak_t) || isempty(out(b).R2R_t) || isempty(out(b).idx_valid_R2R_consec)
                continue
            end

            block = out(b).nrblock_combinedFiles;

            Event.valid_ts = [Event.valid_ts valid_idx + numel(Event.ts)];
            Event.ts = [Event.ts out(b).Rpeak_t];
            Event.intervals = [Event.intervals intervals];
            Event.blocks = [Event.blocks repmat(block, size(out(b).Rpeak_t))];

            tmp_before = -diff([0 out(b).Rpeak_t]);
            tmp_after = diff([out(b).Rpeak_t inf]);
            Event.interval_starts = [Event.interval_starts tmp_before / 2];
            Event.interval_ends = [Event.interval_ends tmp_after / 2];

        end
    case 'microstim'
    case 'state'
        for b = 1:numel(behavior)
            state = cfg.WINDOWS(e).align_state;
            ev = behavior(b).state.Value == state;
            ts = behavior(b).state.timestamps(ev)';
            ts = ts(~isnan(ts) & ~isinf(ts)); % timestamps can be NaN (!), we remove them here
            Event.ts = [Event.ts ts];
            Event.valid_ts = [Event.valid_ts (1:numel(ts)) + numel(Event.valid_ts)];
            Event.blocks = [Event.blocks repmat(behavior(b).block, size(ts))];

            state2times = behavior(b).state.timestamps(behavior(b).state.Value == 2);
            state20times = behavior(b).state.timestamps(behavior(b).state.Value == 20);
            state19times = behavior(b).state.timestamps(behavior(b).state.Value == 19);
            trendtimes = sort([state19times; state20times]);
            tstarts = [];
            tends = [];

            for t = 1:numel(ts)
                tix = find(state2times < ts(t), 1, 'last');
                tends(t) = trendtimes(tix);
                tstarts(t) = state2times(tix);
            end

            Event.interval_starts = [Event.interval_starts tstarts - ts];
            Event.interval_ends = [Event.interval_ends tends - ts];
            Event.intervals = [Event.intervals tends - tstarts];

        end
end

end