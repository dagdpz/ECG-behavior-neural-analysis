function s = ecg_bna_run_settings(s, script_path, workspace_name)
%ECG_BNA_RUN_SETTINGS  Load a settings .m via cd+eval (legacy scripts).
%   New pipeline code: ecg_bna_load_cfg(project, version).

if nargin < 2
    error('ecg_bna_run_settings:NotEnoughInputs', ...
        'Usage: s = ecg_bna_run_settings(s, script_path) [, workspace_name]');
end
if nargin < 1 || isempty(s)
    s = struct();
end
if nargin < 3 || isempty(workspace_name)
    workspace_name = 'cfg';
end

if ~isfile(script_path)
    error('ecg_bna_run_settings:NoFile', 'Settings not found: %s', script_path);
end
[script_dir, script_name] = fileparts(script_path);
cdback = pwd;
cleanup = onCleanup(@() cd(cdback)); %#ok<NASGU>
cd(script_dir);

eval([workspace_name ' = s;']); %#ok<EVLDOT>
eval(script_name); %#ok<EVLDOT>
eval(['s = ' workspace_name ';']); %#ok<EVLDOT>
end