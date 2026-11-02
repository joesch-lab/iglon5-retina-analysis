% build_rf_dataset.m
%
% RGC receptive fields (Figure 4o-r, Extended Data Figure 12a-e, Extended Data Figure 13c-g). Writes
%   data/RGCs_calcium_imaging/rgc_receptive_fields.mat
%
% Inputs (not in the repository): all_rf_wt.mat / all_rf_hom.mat made by group_data_rf.m
% (retina_analysis_Matlab/receptive_fields): for every ROI of the recordings with a noise stimulus, DSI / p
% (recomputed per recording), PD (vector sum), manual ON / ON-OFF label, split spatiotemporal RF and the
% difference-of-gaussians fit (RF_gaussian_mixture.m). Recording k = k-th rfs_of_*.mat file (sorted by name).
% R2 of the fit: get_R_squared in gaussian_fit_quality_histo.m (needs Gaussian_Rot_center.m and
% Gaussian_Sum_Rot_center_surround_sep.m from retina-analysis/gaussian_mixture).
%
% Run from MATLAB:  run('experiments/rgc_calcium_imaging/build_rf_dataset.m')

clear;
D = env_or('IGLON5_DATA_RETINA', '/path/to/data_retina');
addpath(env_or('IGLON5_GAUSS_MIXTURE', fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'matlab_pipeline', 'gaussian_mixture')));
in.WT = struct('rf', fullfile(D, 'thy1jrgeco8.5/rf/all_rf_wt.mat'), 'dir', fullfile(D, 'thy1jrgeco8.5/rf'));
in.KO = struct('rf', fullfile(D, 'thyjrgeco8.5_iglon5_hom/rf/all_rf_hom.mat'), 'dir', fullfile(D, 'thyjrgeco8.5_iglon5_hom/rf'));
RF_SIZE = [101 101];
DSI_THR = 0.3; DSP_THR = 0.05; SNR_THR = 15;

repo_dir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_dir = fullfile(repo_dir, 'data', 'RGCs_calcium_imaging');
fov_map = readtable(fullfile(out_dir, 'fov_retina_map.csv'), 'TextType', 'char');

cells = struct('genotype', {{}}, 'rf_fov', [], 'recording_id', {{}}, 'retina', [], 'retina_id', {{}}, ...
    'dsi', [], 'dsp', [], 'theta', [], 'cell_type', {{}}, 'is_ds', [], 'snr_db', [], ...
    'centre_px', [], 'surround_px', [], 'surround_ratio', [], 'r2_centre', [], 'r2_centre_surround', [], ...
    'has_maps', []);
maps = struct('gauss_centre', [], 'gauss_surround', [], 'rf_temporal', single([]), ...
    'rf_spatial_pd', single([]), 'rf_peak', single([]));
recordings = struct('genotype', {{}}, 'rf_fov', [], 'recording_id', {{}}, 'retina_id', {{}}, 'in_ds_dataset', []);
types = {'', 'ON', 'ON-OFF'};

for g = {'WT', 'KO'}
    G = g{1};
    d = load(in.(G).rf).data;
    files = dir(fullfile(in.(G).dir, 'rfs_of_*.mat'));
    rec = regexp(sort({files.name}), '\d{8}-\d{6}', 'match', 'once');
    assert(numel(rec) == max(d.FOVs), '%s: %d rfs files, %d recordings in all_rf', G, numel(rec), max(d.FOVs));
    m = fov_map(strcmp(fov_map.genotype, G), :);
    for k = 1:numel(rec)
        j = find(strcmp(m.recording_id, rec{k}));
        recordings.genotype{end + 1, 1} = G;
        recordings.rf_fov(end + 1, 1) = k;
        recordings.recording_id{end + 1, 1} = rec{k};
        if isempty(j)
            recordings.retina_id{end + 1, 1} = '';
        else
            recordings.retina_id{end + 1, 1} = m.retina_id{j};
        end
        recordings.in_ds_dataset(end + 1, 1) = ~isempty(j);
    end

    gp = d.gaussfit_data;
    r2 = get_R_squared(gp);
    n = numel(d.DSIs);
    for i = 1:n
        k = d.FOVs(i);
        j = find(strcmp(m.recording_id, rec{k}));
        g_i = gp(i);
        cells.genotype{end + 1, 1} = G;
        cells.rf_fov(end + 1, 1) = k;
        cells.recording_id{end + 1, 1} = rec{k};
        if isempty(j)
            cells.retina(end + 1, 1) = NaN; cells.retina_id{end + 1, 1} = '';
        else
            cells.retina(end + 1, 1) = m.retina(j); cells.retina_id{end + 1, 1} = m.retina_id{j};
        end
        cells.dsi(end + 1, 1) = d.DSIs(i);
        cells.dsp(end + 1, 1) = d.DSPs(i);
        cells.theta(end + 1, 1) = d.theta(i);
        cells.cell_type{end + 1, 1} = types{d.id_ON_and_ONOFF(i) + 1};
        is_ds = d.DSIs(i) > DSI_THR && d.DSPs(i) < DSP_THR;
        cells.is_ds(end + 1, 1) = is_ds;
        snr = 0;
        if ~isempty(g_i.peak2noise_log), snr = g_i.peak2noise_log; end
        cells.snr_db(end + 1, 1) = snr;
        [cpx, spx, ratio] = centre_surround(g_i);
        cells.centre_px(end + 1, 1) = cpx;
        cells.surround_px(end + 1, 1) = spx;
        cells.surround_ratio(end + 1, 1) = ratio;
        cells.r2_centre(end + 1, 1) = r2(i, 1);
        cells.r2_centre_surround(end + 1, 1) = r2(i, 2);
        maps.gauss_centre(end + 1, :) = pad6(g_i.center);
        maps.gauss_surround(end + 1, :) = pad6(g_i.surround);
        maps.rf_temporal(end + 1, :) = single(d.splitrf{i}.temporal(:)');
        has_maps = is_ds && snr > SNR_THR;              % the cells analysed in all RF panels
        cells.has_maps(end + 1, 1) = has_maps;
        r = size(maps.rf_temporal, 1);
        maps.rf_spatial_pd(r, :, :) = nan(RF_SIZE, 'single');
        maps.rf_peak(r, :, :) = nan(RF_SIZE, 'single');
        if has_maps
            maps.rf_spatial_pd(r, :, :) = single(pd_align(d.splitrf{i}.spatial, d.theta(i)));
            if ~isempty(g_i.RFaroundpeak)
                maps.rf_peak(r, :, :) = single(g_i.RFaroundpeak);
            end
        end
    end
    fprintf('%s: %d ROIs, %d DS, %d recordings (%d not in the DS / chirp dataset)\n', G, n, ...
        sum(d.DSIs > DSI_THR & d.DSPs < DSP_THR), numel(rec), sum(~ismember(rec, m.recording_id)));
    clear d gp
end

info = struct();
info.description = ['RGC receptive fields from binary noise (Thy1-jRGECO1a, Iglon5 WT and KO). One row of "cells" ' ...
    'per ROI of the recordings with a noise stimulus; rows of "maps" are the same ROIs.'];
info.cells = ['genotype, rf_fov (recording index in the RF dataset), recording_id, retina / retina_id (empty if the ' ...
    'recording is not in fov_retina_map.csv), dsi / dsp (moving bar, recomputed per recording), theta (PD, rad, ' ...
    'vector sum), cell_type (ON / ON-OFF / '''': manual), is_ds (DSI > 0.3, p < 0.05), snr_db (RF peak-to-noise, ' ...
    '10 log10; 0 if no fit), centre_px / surround_px (pixels in the gaussian-fit masks, 10 um pixels), ' ...
    'surround_ratio (|sum RF in surround mask| / |sum RF in centre mask|, on the RF at peak variance), r2_centre / ' ...
    'r2_centre_surround (R2 of the centre-only and centre+surround fit within the masks), has_maps'];
info.maps = ['gauss_centre / gauss_surround [cell x 6]: [amplitude, x, y, sigma_x, sigma_y, angle]; rf_temporal ' ...
    '[cell x 79]; for DS cells with SNR > 15 dB only (has_maps; NaN otherwise): rf_spatial_pd [cell x 101 x 101] ' ...
    '(split spatial RF, 10 um pixels, rotated so the PD points to +x, sign flipped so the centre is negative; imrotate bilinear crop ' ...
    'as align_and_average_matrices.m), rf_peak (RF at peak variance, used for the fit)'];
save(fullfile(out_dir, 'rgc_receptive_fields.mat'), 'info', 'cells', 'maps', 'recordings', '-v7');
dd = dir(fullfile(out_dir, 'rgc_receptive_fields.mat'));
fprintf('Saved rgc_receptive_fields.mat (%.1f MB)\n', dd.bytes / 1e6);

%% ---------------------------------------------------------------- local functions

function [cpx, spx, ratio] = centre_surround(g)
    % get_area_center_surround_ON_cells.m
    cpx = NaN; spx = NaN; ratio = NaN;
    if isempty(g.center_mask), return; end
    cpx = nnz(g.center_mask);
    spx = nnz(g.surround_mask);
    rf = g.RFaroundpeak;
    ratio = abs(sum(rf(logical(g.surround_mask)), 'all')) ./ abs(sum(rf(logical(g.center_mask)), 'all'));
end

function v = pad6(x)
    v = nan(1, 6);
    if ~isempty(x), v(1:numel(x)) = x(:)'; end
end

function A = pd_align(srf, theta)
    % align_and_average_matrices.m: rotate so the PD points to +x; invert ON centres (centre of the unrotated map > 0)
    [u, v] = pol2cart(theta, 1);
    A = imrotate(srf, rad2deg(atan2(v, u)), 'bilinear', 'crop');
    if mean(srf(48:52, 48:52), 'all') > 0
        A = -A;
    end
end

function r2 = get_R_squared(gprops)
    % gaussian_fit_quality_histo.m: R2 of the centre and centre+surround models within the fitted masks
    n = numel(gprops);
    r2 = nan(n, 2);
    for i = 1:n
        RF = gprops(i).RFaroundpeak;
        if isempty(gprops(i).center) || isempty(RF), continue; end
        [nrow, ncol] = size(RF);
        [xgrid, ygrid] = meshgrid(1:ncol, 1:nrow);
        xdata = cat(3, xgrid, ygrid);
        model_c = reshape(Gaussian_Rot_center(gprops(i).center, xdata), size(RF));
        has_surr = ~isempty(gprops(i).surround);
        if has_surr
            model_cs = reshape(Gaussian_Sum_Rot_center_surround_sep([gprops(i).center, gprops(i).surround], xdata), size(RF));
        else
            model_cs = model_c;
        end
        [rr, cc] = find(gprops(i).center_mask > 0);
        if has_surr
            [rs, cs] = find(gprops(i).surround_mask > 0);
            rr = [rr; rs]; cc = [cc; cs];
        end
        rows = min(rr):max(rr); cols = min(cc):max(cc);
        y = RF(rows, cols); y = y(:);
        sstot = sum((y - mean(y)).^2);
        yc = model_c(rows, cols); ycs = model_cs(rows, cols);
        r2(i, 1) = 1 - sum((yc(:) - y).^2) / sstot;
        r2(i, 2) = 1 - sum((ycs(:) - y).^2) / sstot;
    end
end

function v = env_or(name, default)
    v = getenv(name);
    if isempty(v), v = default; end
end
