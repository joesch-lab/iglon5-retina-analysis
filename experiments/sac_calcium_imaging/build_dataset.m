% build_dataset.m
%
% SAC calcium imaging (Figure 6 c-i): export all SACs of the grouped
% datasets to data/SACs_calcium_imaging/sac_imaging.mat.
%
% Input (not in the repository): wt_rf_grouped_data.mat / ko_rf_grouped_data.mat
% made by get_data_SACs_rf.m (retina_analysis_Matlab/SACs analysis/group_and_clean_data).
% Each holds the SACs kept after ROI de-duplication (clean_SACs_data.m), with
% the split spatiotemporal RF, the gaussian fit and the chirp responses.
% The chirp stimulus waveform is chirps/chirp_waveform.mat in retina_analysis_Matlab.
%
% Only what the analysis uses is exported: spatial and temporal RF, gaussian
% fit parameters, RF SNR, ON/OFF call and chirp responses. Cell selection is
% done by the figure script.
%
% Run from MATLAB:  run('experiments/sac_calcium_imaging/build_dataset.m')
% Override the input folder with IGLON5_SAC_DIR and the waveform with IGLON5_CHIRP_WAVEFORM.

clear;

in_dir = getenv('IGLON5_SAC_DIR');
if isempty(in_dir)
    in_dir = '/path/to/SACs_data';
end
waveform_path = getenv('IGLON5_CHIRP_WAVEFORM');
if isempty(waveform_path)
    waveform_path = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'matlab_pipeline', 'chirps', 'chirp_waveform.mat');
end
files = struct('genotype', {'WT', 'KO'}, 'name', {'wt_rf_grouped_data.mat', 'ko_rf_grouped_data.mat'});

% One KO recording has its chirp response 5 frames early (stimulus timing);
% compare_SAcs_chirp.m shifts it by +5 frames. Stored per FOV, applied by the figure script.
chirp_lag = containers.Map({'20251218-173851'}, {5});

repo_dir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_path = fullfile(repo_dir, 'data', 'SACs_calcium_imaging', 'sac_imaging.mat');

cells = struct('genotype', {{}}, 'rec_id', {{}}, 'mouse_id', {{}}, 'retina_side', {{}}, 'retina_id', {{}}, ...
    'x_pos', [], 'y_pos', [], 'is_on', [], 'snr_db', [], 'centre_px', []);
maps = struct('rf_spatial', single([]), 'rf_temporal', single([]), 'gauss_centre', [], 'gauss_surround', [], ...
    'chirp_rep', single([]), 'chirp_norm', single([]));
n = 0;

for f = 1:numel(files)
    S = load(fullfile(in_dir, files(f).name));
    d = S.sacs_data;
    fprintf('%s: %d cells\n', files(f).genotype, numel(d));
    for k = 1:numel(d)
        c = d(k);
        g = c.gaussian_props;
        n = n + 1;
        cells.genotype{n, 1} = files(f).genotype;
        cells.rec_id{n, 1} = char(string(c.rec_id));
        cells.mouse_id{n, 1} = char(string(c.mouse_id));
        cells.retina_side{n, 1} = char(string(c.retina_left_right));
        % retina = mouse + eye, as add_retina_id_if_missing in compare_SAcs_chirp.m
        cells.retina_id{n, 1} = char(strcat(string(c.mouse_id), "_", string(c.retina_left_right)));
        cells.x_pos(n, 1) = c.x_pos;
        cells.y_pos(n, 1) = c.y_pos;
        cells.is_on(n, 1) = logical(c.is_ON);
        cells.snr_db(n, 1) = 0;
        if isstruct(g) && isfield(g, 'peak2noise_log') && ~isempty(g.peak2noise_log)
            cells.snr_db(n, 1) = g.peak2noise_log;
        end
        cells.centre_px(n, 1) = NaN;
        if isstruct(g) && isfield(g, 'center_mask') && ~isempty(g.center_mask)
            cells.centre_px(n, 1) = nnz(g.center_mask);
        end

        maps.rf_spatial(n, :, :) = single(c.split_rf.spatial);
        maps.rf_temporal(n, :) = single(c.split_rf.temporal(:)');
        maps.gauss_centre(n, :) = g.center;
        maps.gauss_surround(n, :) = g.surround;
        maps.chirp_rep(n, :, :) = single(c.chirp_data_rep);
        maps.chirp_norm(n, :) = single(c.chirp_data_avg(:)');
    end
    clear S d
end

% FOVs (recordings)
[rec_u, i_first] = unique(cells.rec_id, 'stable');
fovs = struct();
fovs.rec_id = rec_u;
fovs.genotype = cells.genotype(i_first);
fovs.retina_id = cells.retina_id(i_first);
fovs.n_cells = cellfun(@(r) sum(strcmp(cells.rec_id, r)), rec_u);
fovs.chirp_lag_frames = cellfun(@(r) lag_or_zero(chirp_lag, r), rec_u);

W = load(waveform_path);
stimulus = struct();
stimulus.chirp_waveform = W.chirp_waveform(:)';
stimulus.chirp_frame_rate_hz = 10;
stimulus.chirp_waveform_rate_hz = 100;

info = struct();
info.description = ['SAC calcium imaging (ChAT-Cre, AAV NES-jRGECO1a; Figure 6 c-i). One row of "cells" per SAC ' ...
    '(after ROI de-duplication, clean_SACs_data.m); rows of "maps" are the same cells.'];
info.source = in_dir;
info.cells = ['genotype, rec_id (FOV), mouse_id, retina_side, retina_id (mouse_eye), x_pos/y_pos (ROI centroid, px), ' ...
    'is_on (centre of the spatial RF positive), snr_db (RF peak-to-noise, 10 log10, 0 if no fit), centre_px ' ...
    '(pixels in the gaussian-fit centre mask, 10 um pixels)'];
info.maps = ['rf_spatial [cell x 101 x 101] and rf_temporal [cell x 79]: split spatiotemporal RF (10 um pixels); ' ...
    'gauss_centre / gauss_surround [cell x 6]: gaussian fit [amplitude, x, y, sigma_x, sigma_y, angle] (masks = ' ...
    'ellipses from parameters 2:6, RF_gaussian_mixture.m); chirp_rep [cell x frame x repeat]: chirp dF/F, 10 Hz, ' ...
    'baseline (median of frames 1-18) subtracted; chirp_norm [cell x frame]: median over repeats, normalised to max |.|'];
info.chirp_lag = ['fovs.chirp_lag_frames: shift (frames, positive = later) applied to that recording''s chirp in ' ...
    'compare_SAcs_chirp.m to align it with the stimulus'];

save(out_path, 'info', 'cells', 'maps', 'fovs', 'stimulus', '-v7');
dd = dir(out_path);
fprintf('Saved %s (%.1f MB) | %d cells, %d FOVs\n', out_path, dd.bytes / 1e6, n, numel(rec_u));

function v = lag_or_zero(m, key)
    v = 0;
    if isKey(m, key)
        v = m(key);
    end
end
