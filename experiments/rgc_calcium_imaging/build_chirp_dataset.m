% build_chirp_dataset.m
%
% RGC chirp responses and functional clusters (Figure 4c-d, Extended Data Figure 10c-f,
% Extended Data Figure 11n-o). Writes
%   data/RGCs_calcium_imaging/rgc_chirp.mat
%   data/RGCs_calcium_imaging/fov_retina_map.csv   (recording -> retina, used by all RGC datasets)
%
% Input (not in the repository): chirp_data_wt_hom_igLON5.mat, made by main_chirps_analysis_compare_ds.m
% (retina_analysis_Matlab, Iglon5 configuration): all ROIs of the 15 WT and 24 KO recordings,
% chirp quality index, the 14 GMM clusters (WT and KO clustered together, QI > 0.45) and the
% moving-bar DSI / DSp of every ROI. The clustering was not seeded, so the cluster labels are
% taken from this file and not recomputed.
%
% Recording order: FOV k is the k-th dsi_*.mat file (sorted by name = date-time) of each genotype.
% Retinas: number of consecutive recordings per retina, confirmed by the experimenter.
%
% Run from MATLAB:  run('experiments/rgc_calcium_imaging/build_chirp_dataset.m')
% Override inputs with IGLON5_CHIRP_FILE, IGLON5_WT_DSI_DIR, IGLON5_KO_DSI_DIR, IGLON5_CHIRP_WAVEFORM.

clear;

chirp_file = env_or('IGLON5_CHIRP_FILE', '/path/to/data_retina/chirp_data_wt_hom_igLON5.mat');
dsi_dir.WT = env_or('IGLON5_WT_DSI_DIR', '/path/to/data_retina/thy1jrgeco8.5/dsi');
dsi_dir.KO = env_or('IGLON5_KO_DSI_DIR', '/path/to/data_retina/thyjrgeco8.5_iglon5_hom/dsi');
waveform_file = env_or('IGLON5_CHIRP_WAVEFORM', ...
    fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'matlab_pipeline', 'chirps', 'chirp_waveform.mat'));

recordings_per_retina.WT = [2, 3, 1, 3, 3, 2, 1];               % 7 retinas, 15 recordings
recordings_per_retina.KO = [1, 1, 3, 3, 3, 3, 2, 1, 2, 2, 3];   % 11 retinas, 24 recordings

repo_dir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_dir = fullfile(repo_dir, 'data', 'RGCs_calcium_imaging');

%% Recording -> retina map
genotype = {}; fov = []; recording_id = {}; retina = [];
for g = {'WT', 'KO'}
    files = dir(fullfile(dsi_dir.(g{1}), 'dsi_*.mat'));
    names = sort({files.name});
    ids = regexp(names, '\d{8}-\d{6}', 'match', 'once');
    ret = repelem(1:numel(recordings_per_retina.(g{1})), recordings_per_retina.(g{1}));
    assert(numel(ids) == numel(ret), '%s: %d recordings but retina list covers %d', g{1}, numel(ids), numel(ret));
    genotype = [genotype; repmat(g, numel(ids), 1)]; %#ok<AGROW>
    fov = [fov; (1:numel(ids))']; %#ok<AGROW>
    recording_id = [recording_id; ids(:)]; %#ok<AGROW>
    retina = [retina; ret(:)]; %#ok<AGROW>
end
retina_id = strcat(genotype, '_retina', arrayfun(@num2str, retina, 'UniformOutput', false));
fov_map = table(genotype, fov, recording_id, retina, retina_id);
writetable(fov_map, fullfile(out_dir, 'fov_retina_map.csv'));

%% Cells
S = load(chirp_file);
c = S.chirps_data;
src = struct('WT', struct('avg', 'chirps_avg_wt', 'raw', 'not_norm_wt', 'qi', 'chirps_qi_wt', 'sel', 'sel_idx_wt', ...
                          'grp', 'group_idx_wt', 'dsi', 'DSI_wt', 'dsp', 'DSp_wt', 'fov', 'idxs_FOV_wt'), ...
             'KO', struct('avg', 'chirps_avg_mut', 'raw', 'not_norm_hom', 'qi', 'chirps_qi_mut', 'sel', 'sel_idx_hom', ...
                          'grp', 'group_idx_hom', 'dsi', 'DSI_mut', 'dsp', 'DSp_mut', 'fov', 'idxs_FOV_mut'));

cells = struct('genotype', {{}}, 'fov', [], 'recording_id', {{}}, 'retina', [], 'retina_id', {{}}, ...
    'qi', [], 'passes_qi', [], 'cluster', [], 'dsi', [], 'dsp', []);
maps = struct('chirp_norm', single([]), 'chirp_dff', single([]));
for g = {'WT', 'KO'}
    f = src.(g{1});
    n = numel(c.(f.qi));
    m = fov_map(strcmp(fov_map.genotype, g{1}), :);
    fov_c = c.(f.fov)(:);
    sel = logical(c.(f.sel)(:));
    cl = zeros(n, 1);
    cl(sel) = c.(f.grp)(:);                       % cluster labels exist for QI-passing cells only
    cells.genotype = [cells.genotype; repmat(g, n, 1)];
    cells.fov = [cells.fov; fov_c];
    cells.recording_id = [cells.recording_id; m.recording_id(fov_c)];
    cells.retina = [cells.retina; m.retina(fov_c)];
    cells.retina_id = [cells.retina_id; m.retina_id(fov_c)];
    cells.qi = [cells.qi; c.(f.qi)(:)];
    cells.passes_qi = [cells.passes_qi; sel];
    cells.cluster = [cells.cluster; cl];
    cells.dsi = [cells.dsi; c.(f.dsi)(:)];
    cells.dsp = [cells.dsp; c.(f.dsp)(:)];
    maps.chirp_norm = [maps.chirp_norm; single(c.(f.avg)')];
    maps.chirp_dff = [maps.chirp_dff; single(squeeze(mean(c.(f.raw), 2))')];   % mean over the 6 repeats
    fprintf('%s: %d ROIs, %d pass QI, %d recordings\n', g{1}, n, sum(sel), numel(unique(fov_c)));
end

W = load(waveform_file);
stimulus = struct('chirp_waveform', W.chirp_waveform(:)', 'chirp_waveform_rate_hz', 100, 'frame_rate_hz', 10);

info = struct();
info.description = ['RGC responses to the chirp stimulus (Thy1-jRGECO1a, Iglon5 WT and KO), one row of "cells" per ROI; ' ...
    'rows of "maps" are the same ROIs.'];
info.source = chirp_file;
info.cells = ['genotype, fov (recording index within genotype), recording_id, retina (index within genotype), retina_id, ' ...
    'qi (quality index, Baden et al. 2016, repeats 2-6), passes_qi (QI > 0.45, used for clustering), cluster (1-14, ' ...
    'GMM on PCA of the normalised traces, WT and KO together; 0 = not clustered), dsi / dsp (moving bar DSI and ' ...
    'shuffle p-value, 500 shuffles)'];
info.maps = ['chirp_norm [cell x frame]: baseline-subtracted, normalised chirp response (used for clustering); ' ...
    'chirp_dff [cell x frame]: dF/F averaged over the 6 repeats, not normalised. 10 Hz frames.'];

save(fullfile(out_dir, 'rgc_chirp.mat'), 'info', 'cells', 'maps', 'stimulus', '-v7');
d = dir(fullfile(out_dir, 'rgc_chirp.mat'));
fprintf('Saved rgc_chirp.mat (%.1f MB) and fov_retina_map.csv\n', d.bytes / 1e6);

function v = env_or(name, default)
    v = getenv(name);
    if isempty(v), v = default; end
end
