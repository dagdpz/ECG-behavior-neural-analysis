function ecg_bna_setup_path()
%ECG_BNA_SETUP_PATH  Add repo root, ecg_bna_plotting, and external/ to the MATLAB path.

persistent done
if done
    return;
end

repo_root = fileparts(mfilename('fullpath'));
plot_dir = fullfile(repo_root, 'ecg_bna_plotting');
external_dir = fullfile(repo_root, 'external');

if isfolder(repo_root)
    addpath(repo_root);
end
if isfolder(plot_dir)
    addpath(plot_dir);
end
if isfolder(external_dir)
    addpath(external_dir);
end

done = true;
end