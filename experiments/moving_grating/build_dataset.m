% build_dataset.m
%
% Moving gratings at 4 speeds (Figure 6 i-j): export all imaged RGCs (Thy1-jRGECO1a)
% to data/moving_grating_dataset/moving_grating.mat.
%
% Input (not in the repository): wt_/ko_grating_data_max_prefnull_dff.mat made by
% group_data_grating_dff.m (retina_analysis_Matlab/direction_selectivity_speeds_analysis/grating):
% per cell, for each speed, DSI from raw dF/F (computeDSI_raw: max response, preferred vs null,
% 500 shuffles), its shuffle p-value, preferred direction and the mean response per direction.
%
% Run from MATLAB:  run('experiments/moving_grating/build_dataset.m')
% Override the input folder with the environment variable IGLON5_GRATING_DIR.

clear;

in_dir = getenv('IGLON5_GRATING_DIR');
if isempty(in_dir)
    in_dir = '/path/to/gratings_speed_analysis';
end
files = struct('genotype', {'WT', 'KO'}, ...
    'name', {'wt_grating_data_max_prefnull_dff.mat', 'ko_grating_data_max_prefnull_dff.mat'});
n_dir = 12;

repo_dir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_path = fullfile(repo_dir, 'data', 'moving_grating_dataset', 'moving_grating.mat');

cells = struct('genotype', {{}}, 'fov_id', {{}}, 'retina_id', {{}});
maps = struct('mean_resp', []);
speeds = [];
params_src = struct();

for f = 1:numel(files)
    S = load(fullfile(in_dir, files(f).name));
    d = S.dataset;
    if isempty(speeds)
        speeds = S.params.grating_speeds(:)';
        params_src = S.params;
        for s = 1:numel(speeds)
            tag = speed_to_tag(speeds(s));
            for v = {'dsi', 'dsp', 'theta', 'vectsum'}
                cells.([v{1} '_' tag]) = [];
            end
        end
    end
    n = numel(d.FOV_id);
    fprintf('%s: %d cells, %d FOVs\n', files(f).genotype, n, numel(unique(d.FOV_id)));
    cells.genotype = [cells.genotype; repmat({files(f).genotype}, n, 1)];
    cells.fov_id = [cells.fov_id; cellfun(@char, d.FOV_id(:), 'UniformOutput', false)];
    cells.retina_id = [cells.retina_id; cellfun(@char, d.retina_id(:), 'UniformOutput', false)];
    resp = nan(n, numel(speeds), n_dir);
    for s = 1:numel(speeds)
        tag = speed_to_tag(speeds(s));
        cells.(['dsi_' tag]) = [cells.(['dsi_' tag]); d.(['DSI_grating_' tag])(:)];
        cells.(['dsp_' tag]) = [cells.(['dsp_' tag]); d.(['DSp_grating_' tag])(:)];
        cells.(['theta_' tag]) = [cells.(['theta_' tag]); d.(['theta_grating_' tag])(:)];
        cells.(['vectsum_' tag]) = [cells.(['vectsum_' tag]); d.(['vectsum_grating_' tag])(:)];
        r = d.(['mean_grating_resp_' tag]);
        for k = 1:n
            if numel(r{k}) == n_dir
                resp(k, s, :) = r{k}(:);
            end
        end
    end
    maps.mean_resp = [maps.mean_resp; single(resp)];
    clear S d
end

stimulus = struct();
stimulus.speeds_cyc_per_s = speeds;
stimulus.spatial_freq_cyc_per_px = 0.01;      % specParams.f of the grating stimulus
stimulus.um_per_px = 2.5;                      % projector pixel size (gives 125-1000 um/s, as in the figure)
stimulus.speeds_um_per_s = speeds / stimulus.spatial_freq_cyc_per_px * stimulus.um_per_px;
stimulus.directions_deg = 0:30:330;
stimulus.frame_rate_hz = params_src.fs;

info = struct();
info.description = ['Moving gratings, 4 speeds, 12 directions (Figure 6 i-j). Thy1-jRGECO1a RGCs, Iglon5 WT and KO. ' ...
    'One row of "cells" per ROI; maps.mean_resp has the same rows.'];
info.source = in_dir;
info.cells = ['genotype, fov_id (recording), retina_id (mouse_eye); per speed tag (0p5, 1, 2, 4 cyc/s): dsi_* ' ...
    '(DSI from raw dF/F, max response, preferred vs null direction), dsp_* (shuffle p-value, 500 shuffles), ' ...
    'theta_* (preferred direction, rad), vectsum_* (normalised vector sum)'];
info.maps = 'mean_resp [cell x speed x direction]: mean dF/F response per direction (order = stimulus.directions_deg)';
info.dsi_method = sprintf('%s, func %s, %s, %d shuffles', params_src.dsi_method, params_src.func_dsi, ...
    params_src.type_comput, params_src.num_shuff);

save(out_path, 'info', 'cells', 'maps', 'stimulus', '-v7');
dd = dir(out_path);
fprintf('Saved %s (%.1f MB) | %d cells\n', out_path, dd.bytes / 1e6, numel(cells.genotype));

function tag = speed_to_tag(speed)
    tag = strrep(num2str(speed), '.', 'p');
end
