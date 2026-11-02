% build_dataset.m
%
% Gabazine experiment (Extended Data Figure 14): export all WT ROIs matched
% between the control and the gabazine recording to
% data/gabazine_experiment/gabazine.mat, with flags for the cells plotted.
%
% Input (not in the repository): per-FOV files made by get_data_gabazine.m
% (retina_analysis_Matlab/gabazine_experiments), ROIMatchPub roi_match_*.mat
% files and the ds_*.mat files (for Suite2p iscell and the exposure time):
%   <root>/wt/<retina>/grouped_fov/gabazine_fov_<stamp>.mat
%   <root>/wt/<retina>/roi_match_<date>_<control>_<gabazine>.mat
% Only WT FOVs are used; folders containing 'bad retinas' or 'not good' are skipped.
%
% Cells plotted (flags in the "cells" table):
%   panels a-b: DS cells of the example FOV (WT retina2)
%   panels c-e: WT ON-OFF DS cells with RF SNR > 15 dB in both recordings
%   DS = DSI > 0.3 and DSp < 0.05 in the control recording.
% Pairing, ON-OFF call, SNR, centre / surround masks and PD alignment are
% copied from rf_ON_OFF_DSGCs_with_gabazine.m and align_and_average_matrices.m
% so that the exported values are identical to the original analysis.
%
% Run from MATLAB:  run('experiments/gabazine/build_dataset.m')
% Override the input folder with the environment variable IGLON5_GABAZINE_DIR.

clear;

experiment_root = getenv('IGLON5_GABAZINE_DIR');
if isempty(experiment_root)
    experiment_root = '/path/to/gabazine experiment/after_projector_change';
end
skip_folder_tokens = {'bad retinas', 'not good'};
example_retina = 'WT retina2';
DSI_thr = 0.3;
DSp_thr = 0.05;
SNR_thr_dB = 15;
cent_size_max_px = 2000;
rf_size = [101 101];
n_dir = 8;
max_bar_frames = 125;        % frames per bar direction differ between recordings (119 / 120); NaN-padded

repo_dir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_path = fullfile(repo_dir, 'data', 'gabazine_experiment', 'gabazine.mat');

%% Discover WT FOV pairs
pairs = discover_gabazine_pairs(experiment_root, skip_folder_tokens);
pairs = pairs(strcmp({pairs.genotype}, 'WT'));
fprintf('Found %d WT FOV pair(s)\n', numel(pairs));

%% Collect all matched pairs
cells = struct('retina', {{}}, 'fov', [], 'roi_control', [], 'roi_gabazine', [], ...
    'is_ds_control', [], 'in_panels_ab', [], 'in_panels_cde', [], 'centre_ok', [], ...
    'dsi_control', [], 'dsi_gabazine', [], 'dsp_control', [], 'dsp_gabazine', [], ...
    'theta_control', [], 'theta_gabazine', [], 'snr_control', [], 'snr_gabazine', [], ...
    'is_onoff_control', [], 'centre_px_control', [], 'centre_px_gabazine', [], ...
    'surround_ratio_control', [], 'surround_ratio_gabazine', []);
maps = struct('rf_control', single([]), 'rf_gabazine', single([]), ...
    'rf_control_pd', single([]), 'rf_gabazine_pd', single([]), ...
    'bar_control', single([]), 'bar_gabazine', single([]), ...
    'bar_response_control', single([]), 'bar_response_gabazine', single([]));
fovs = struct('retina', {{}}, 'rec_control', {{}}, 'rec_gabazine', {{}}, ...
    'n_rois_control', [], 'n_rois_gabazine', [], 'n_matched', [], 'exposure_ms', []);
bar_angles = [];
n_row = 0;

for i = 1:numel(pairs)
    P = pairs(i);
    fprintf('\n=== %s | %s -> %s ===\n', P.label, P.stamp_b, P.stamp_a);
    [idx_b, idx_a, cells_b, cells_a, fov_b, exposure_ms] = match_gabazine_pair(P);
    if isempty(bar_angles) && isfield(fov_b, 'bar_angles')
        bar_angles = fov_b.bar_angles(:);
    end

    fovs.retina{end + 1, 1} = P.label;
    fovs.rec_control{end + 1, 1} = P.stamp_b;
    fovs.rec_gabazine{end + 1, 1} = P.stamp_a;
    fovs.n_rois_control(end + 1, 1) = numel(cells_b);
    fovs.n_rois_gabazine(end + 1, 1) = numel(cells_a);
    fovs.n_matched(end + 1, 1) = numel(idx_b);
    fovs.exposure_ms(end + 1, 1) = exposure_ms;

    n_ab = 0;
    n_cde = 0;
    for k = 1:numel(idx_b)
        cb = cells_b(idx_b(k));
        ca = cells_a(idx_a(k));
        dsi_b = scalar_or_nan(cb, 'DSI');
        dsp_b = scalar_or_nan(cb, 'DSp');
        is_ds = dsp_b < DSp_thr && dsi_b > DSI_thr;
        [cpx_b, r_b] = cell_cent_ratio(cb);
        [cpx_a, r_a] = cell_cent_ratio(ca);
        th_b = cell_theta(cb);
        snr_b = cell_snr(cb);
        snr_a = cell_snr(ca);
        onoff = cell_is_onoff(cb);
        in_ab = is_ds && strcmp(P.label, example_retina);
        in_cde = is_ds && snr_b > SNR_thr_dB && snr_a > SNR_thr_dB && onoff ...
            && ~isempty(cell_spatial(cb)) && ~isempty(cell_spatial(ca)) ...
            && isfinite(cpx_b) && isfinite(cpx_a) && isfinite(th_b);

        n_row = n_row + 1;
        n_ab = n_ab + in_ab;
        n_cde = n_cde + in_cde;
        cells.retina{n_row, 1} = P.label;
        cells.fov(n_row, 1) = i;
        cells.roi_control(n_row, 1) = idx_b(k);
        cells.roi_gabazine(n_row, 1) = idx_a(k);
        cells.is_ds_control(n_row, 1) = is_ds;
        cells.in_panels_ab(n_row, 1) = in_ab;
        cells.in_panels_cde(n_row, 1) = in_cde;
        cells.centre_ok(n_row, 1) = cpx_b < cent_size_max_px && cpx_a < cent_size_max_px;
        cells.dsi_control(n_row, 1) = dsi_b;
        cells.dsi_gabazine(n_row, 1) = scalar_or_nan(ca, 'DSI');
        cells.dsp_control(n_row, 1) = dsp_b;
        cells.dsp_gabazine(n_row, 1) = scalar_or_nan(ca, 'DSp');
        cells.theta_control(n_row, 1) = th_b;
        cells.theta_gabazine(n_row, 1) = cell_theta(ca);
        cells.snr_control(n_row, 1) = snr_b;
        cells.snr_gabazine(n_row, 1) = snr_a;
        cells.is_onoff_control(n_row, 1) = onoff;
        cells.centre_px_control(n_row, 1) = cpx_b;
        cells.centre_px_gabazine(n_row, 1) = cpx_a;
        cells.surround_ratio_control(n_row, 1) = r_b;
        cells.surround_ratio_gabazine(n_row, 1) = r_a;

        sb = resized_spatial(cb, rf_size);
        sa = resized_spatial(ca, rf_size);
        maps.rf_control(n_row, :, :) = single(sb);
        maps.rf_gabazine(n_row, :, :) = single(sa);
        maps.rf_control_pd(n_row, :, :) = nan(rf_size, 'single');   % PD alignment only meaningful for DS cells
        maps.rf_gabazine_pd(n_row, :, :) = nan(rf_size, 'single');
        if is_ds
            maps.rf_control_pd(n_row, :, :) = single(pd_align(sb, th_b));
            maps.rf_gabazine_pd(n_row, :, :) = single(pd_align(sa, th_b));   % aligned to the control PD
        end
        maps.bar_control(n_row, :, :) = single(bar_by_direction(cb, n_dir, max_bar_frames));
        maps.bar_gabazine(n_row, :, :) = single(bar_by_direction(ca, n_dir, max_bar_frames));
        maps.bar_response_control(n_row, :) = single(row_or_nan(cb, 'bar_response', n_dir));
        maps.bar_response_gabazine(n_row, :) = single(row_or_nan(ca, 'bar_response', n_dir));
    end
    fprintf('  matched=%d  DS=%d  panels a-b=%d  panels c-e=%d\n', numel(idx_b), ...
        sum(cells.is_ds_control(cells.fov == i)), n_ab, n_cde);
end

%% Save
info = struct();
info.description = ['Gabazine experiment (Extended Data Fig 14), WT. ROIs matched between a control and a ' ...
    'gabazine recording of the same FOV (Thy1-jRGECO1a, ROIMatchPub). One row of "cells" per matched ' ...
    'pair (all WT pairs, plotted or not); rows of "maps" are the same pairs.'];
info.source = experiment_root;
info.selection = sprintf(['is_ds_control: DSI > %g and DSp < %g in the control recording. in_panels_ab: DS ' ...
    'cells of %s. in_panels_cde: DS, ON-OFF (control), RF SNR > %g dB in both recordings. centre_ok: centre ' ...
    '< %d px in both recordings (centre size / surround statistics)'], DSI_thr, DSp_thr, example_retina, ...
    SNR_thr_dB, cent_size_max_px);
info.cells = ['retina, fov (row in "fovs"), roi_* (ROI index in each recording), selection flags, dsi_*/dsp_* ' ...
    '(moving-bar DSI and its shuffle p-value), theta_* (PD, rad), snr_* (RF peak-to-noise, dB), ' ...
    'is_onoff_control, centre_px_* (pixels in the gaussian-fit centre mask, 10 um pixels), surround_ratio_* ' ...
    '(|sum RF in surround mask| / |sum RF in centre mask|)'];
info.maps = ['rf_* [cell x 101 x 101]: spatial RF (10 um pixels), NaN if no RF. rf_*_pd (DS cells only, NaN ' ...
    'otherwise): rotated so the control PD points to +x, sign flipped so the centre is negative (imrotate bilinear crop, as in ' ...
    'align_and_average_matrices.m). bar_* [cell x direction x frame]: normalised moving-bar response, ' ...
    '8 directions (order = bar_angles), 119 or 120 frames per direction, NaN-padded. bar_response_* ' ...
    '[cell x direction]: response per direction'];
info.frame_rate = 'fovs.exposure_ms: camera exposure per frame (ms)';

save(out_path, 'info', 'cells', 'maps', 'fovs', 'bar_angles', '-v7');
d = dir(out_path);
fprintf('\nSaved %s (%.1f MB) | %d matched pairs, %d DS (panels a-b %d, panels c-e %d)\n', out_path, ...
    d.bytes / 1e6, n_row, sum(cells.is_ds_control), sum(cells.in_panels_ab), sum(cells.in_panels_cde));

%% ===================== local functions =====================
% Copied from retina_analysis_Matlab (rf_ON_OFF_DSGCs_with_gabazine.m,
% align_and_average_matrices.m); only the return values were adapted.

function pairs = discover_gabazine_pairs(root, skip_tokens)
    matches = dir(fullfile(root, '**', 'roi_match_*.mat'));
    pairs = struct('label', {}, 'genotype', {}, 'folder', {}, ...
        'path_match', {}, 'path_b', {}, 'path_a', {}, 'stamp_b', {}, 'stamp_a', {});
    for i = 1:numel(matches)
        folder = matches(i).folder;
        if should_skip_path(folder, skip_tokens)
            fprintf('Skip (bad/not-good folder): %s\n', folder);
            continue;
        end
        tok = regexp(matches(i).name, 'roi_match_(\d{8})_(\d{6})_(\d{6})\.mat', 'tokens', 'once');
        if isempty(tok)
            warning('Could not parse stamps from %s', matches(i).name);
            continue;
        end
        stamp_b = sprintf('%s-%s', tok{1}, tok{2});
        stamp_a = sprintf('%s-%s', tok{1}, tok{3});
        grouped = fullfile(folder, 'grouped_fov');
        path_b = fullfile(grouped, sprintf('gabazine_fov_%s.mat', stamp_b));
        path_a = fullfile(grouped, sprintf('gabazine_fov_%s.mat', stamp_a));
        if ~exist(path_b, 'file') || ~exist(path_a, 'file')
            fprintf('Skip (missing grouped_fov): %s\n', folder);
            continue;
        end
        [label, genotype] = fov_label_from_path(folder, root);
        pairs(end + 1) = struct('label', label, 'genotype', genotype, 'folder', folder, ... %#ok<AGROW>
            'path_match', fullfile(folder, matches(i).name), 'path_b', path_b, 'path_a', path_a, ...
            'stamp_b', stamp_b, 'stamp_a', stamp_a);
    end
end

function tf = should_skip_path(folder, tokens)
    tf = any(cellfun(@(t) contains(lower(folder), lower(t)), tokens));
end

function [label, genotype] = fov_label_from_path(folder, root)
    rel = strrep(folder, root, '');
    rel = strrep(rel, filesep, '/');
    rel = regexprep(rel, '^/+', '');
    if contains(lower(rel), '/ko/') || startsWith(lower(rel), 'ko/') || strcmpi(rel, 'ko')
        genotype = 'KO';
    elseif contains(lower(rel), '/wt/') || startsWith(lower(rel), 'wt/') || strcmpi(rel, 'wt')
        genotype = 'WT';
    else
        genotype = 'NA';
    end
    parts = strsplit(rel, '/');
    label = strtrim(sprintf('%s %s', genotype, parts{end}));
end

function [idx_b, idx_a, cells_b, cells_a, fov_b, exposure_ms] = match_gabazine_pair(P)
    fov_b = unwrap_fov(load(P.path_b));
    fov_a = unwrap_fov(load(P.path_a));
    roi_map = load(P.path_match);
    cells_b = fov_b.cells(:);
    cells_a = fov_a.cells(:);

    map_mat = roi_map.roiMatchData.allSessionMapping;
    [is_b, exposure_ms] = load_iscell_ids(fov_b);
    is_a = load_iscell_ids(fov_a);
    idx_b = remap_roimatch_ids(map_mat(:, 1), is_b, numel(cells_b));
    idx_a = remap_roimatch_ids(map_mat(:, 2), is_a, numel(cells_a));
    valid_map = idx_b > 0 & idx_a > 0 & isfinite(idx_b) & isfinite(idx_a) ...
        & idx_b <= numel(cells_b) & idx_a <= numel(cells_a);
    idx_b = idx_b(valid_map);
    idx_a = idx_a(valid_map);
end

function fov = unwrap_fov(S)
    if isfield(S, 'fov_data')
        fov = S.fov_data;
    else
        fn = fieldnames(S);
        fov = S.(fn{1});
    end
end

function [ids, exposure_ms] = load_iscell_ids(fov)
    % ROIMatchPub IDs are ranks among Suite2p iscell==1 ROIs; the grouped files keep all ROIs.
    S = load(fov.path_ds);
    ds = S.ds;
    exposure_ms = NaN;
    if isfield(ds, 'exposure_time')
        exposure_ms = double(ds.exposure_time);
    end
    flag = ds.iscell;
    if size(flag, 2) > 1
        flag = flag(:, 1);
    end
    ids = find(flag == 1);
end

function idx = remap_roimatch_ids(rank, iscell_ids, n_cells)
    rank = double(rank(:));
    n_iscell = numel(iscell_ids);
    if n_iscell == n_cells
        idx = rank;
        return;
    end
    idx = nan(size(rank));
    ok = rank >= 1 & rank <= n_iscell & isfinite(rank);
    idx(ok) = iscell_ids(rank(ok));
end

function v = scalar_or_nan(c, field)
    v = NaN;
    if isfield(c, field) && ~isempty(c.(field))
        v = double(c.(field));
    end
end

function y = row_or_nan(c, field, n)
    y = nan(1, n);
    if isfield(c, field) && numel(c.(field)) == n
        y = double(c.(field)(:))';
    end
end

function B = bar_by_direction(c, n_dir, max_frames)
    % bar_cell_activity is the 8 directions concatenated -> [direction x frame], NaN-padded
    B = nan(n_dir, max_frames);
    if ~isfield(c, 'bar_cell_activity') || isempty(c.bar_cell_activity)
        return;
    end
    y = double(c.bar_cell_activity(:));
    n_t = numel(y) / n_dir;
    if n_t ~= round(n_t) || n_t > max_frames
        error('bar_cell_activity has %d samples: not %d directions x <= %d frames', numel(y), n_dir, max_frames);
    end
    B(:, 1:n_t) = reshape(y, n_t, n_dir)';
end

function tf = cell_is_onoff(c)
    tf = false;
    n_dir = 8;
    y = [];
    if isfield(c, 'bar_cell_activity') && ~isempty(c.bar_cell_activity)
        y = double(c.bar_cell_activity(:))';
    end
    if ~isempty(y) && mod(numel(y), n_dir) == 0
        trlen = numel(y) / n_dir;
        tri = reshape(y, trlen, n_dir);
        if isfield(c, 'bar_response') && numel(c.bar_response) == n_dir
            [~, pd] = max(c.bar_response(:));
        else
            [~, pd] = max(max(tri, [], 1));
        end
        tr = movmedian(tri(:, pd), 3);
        min_dist = max(10, round(trlen / 10));
        try
            [pks, locs] = findpeaks(tr, 'MinPeakHeight', mean(tr), 'MinPeakDistance', min_dist, 'NPeaks', 2);
        catch
            pks = []; locs = [];
        end
        if numel(pks) >= 2 && (max(locs) - min(locs)) >= min_dist
            tf = true;
            return;
        end
    end

    if isfield(c, 'bar_dff') && ~isempty(c.bar_dff)
        dff = double(c.bar_dff);
        if ndims(dff) == 3
            avg = squeeze(mean(dff, 1));
        else
            avg = squeeze(dff);
        end
        if size(avg, 1) ~= n_dir && size(avg, 2) == n_dir
            avg = avg';
        end
        if size(avg, 1) == n_dir
            if isfield(c, 'bar_response') && numel(c.bar_response) == n_dir
                [~, pd] = max(c.bar_response(:));
            else
                [~, pd] = max(max(avg, [], 2));
            end
            tr = movmedian(avg(pd, :)', 3);
            min_dist = max(10, round(numel(tr) / 10));
            try
                [pks, locs] = findpeaks(tr, 'MinPeakHeight', mean(tr), 'MinPeakDistance', min_dist, 'NPeaks', 2);
            catch
                pks = []; locs = [];
            end
            if numel(pks) >= 2 && (max(locs) - min(locs)) >= min_dist
                tf = true;
                return;
            end
        end
    end

    if isfield(c, 'chirp_data_avg') && ~isempty(c.chirp_data_avg)
        ch = double(c.chirp_data_avg(:));
        n = numel(ch);
        if n >= 20
            n1 = max(1, round(0.25 * n));
            n2 = min(n, max(n1 + 1, round(0.55 * n)));
            thr = 0.2 * max(abs(ch));
            tf = max(ch(1:n1)) > thr && max(ch(n2:end)) > thr;
        end
    end
end

function snr = cell_snr(c)
    snr = 0;
    if isfield(c, 'snr') && ~isempty(c.snr) && isfinite(c.snr)
        snr = c.snr;
        return;
    end
    g = [];
    if isfield(c, 'gaussian_props') && ~isempty(c.gaussian_props)
        g = c.gaussian_props;
    end
    if ~isempty(g) && isfield(g, 'peak2noise_log') && ~isempty(g.peak2noise_log)
        snr = g.peak2noise_log;
        return;
    end
    if ~isempty(g) && isfield(g, 'peak2noise') && ~isempty(g.peak2noise)
        snr = 10 * log10(max(double(g.peak2noise), eps));
    end
end

function srf = cell_spatial(c)
    srf = [];
    if isfield(c, 'split_rf') && ~isempty(c.split_rf)
        sr = c.split_rf;
        if iscell(sr)
            sr = sr{1};
        end
        if isstruct(sr) && isfield(sr, 'spatial') && ~isempty(sr.spatial)
            srf = sr.spatial;
            return;
        end
    end
    if isfield(c, 'gaussian_props') && ~isempty(c.gaussian_props) ...
            && isfield(c.gaussian_props, 'RFaroundpeak') && ~isempty(c.gaussian_props.RFaroundpeak)
        srf = c.gaussian_props.RFaroundpeak;
    end
end

function srf = resized_spatial(c, rf_size)
    srf = cell_spatial(c);
    if isempty(srf)
        srf = nan(rf_size);
    elseif ~isequal(size(srf), rf_size)
        srf = imresize(srf, rf_size);
    end
end

function theta = cell_theta(c)
    theta = NaN;
    if isfield(c, 'vecTheta') && ~isempty(c.vecTheta) && isfinite(c.vecTheta)
        theta = c.vecTheta;
    elseif isfield(c, 'PDs') && ~isempty(c.PDs) && isfinite(c.PDs)
        theta = c.PDs;
    end
end

function [cent_px, ratio] = cell_cent_ratio(c)
    cent_px = NaN;
    ratio = NaN;
    g = [];
    if isfield(c, 'gaussian_props') && ~isempty(c.gaussian_props)
        g = c.gaussian_props;
    end
    if isempty(g)
        return;
    end
    cm = [];
    if isfield(g, 'center_mask') && ~isempty(g.center_mask)
        cm = logical(g.center_mask);
    end
    sm = [];
    if isfield(g, 'surround_mask') && ~isempty(g.surround_mask)
        sm = logical(g.surround_mask);
    end
    rf = [];
    if isfield(g, 'RFaroundpeak') && ~isempty(g.RFaroundpeak)
        rf = g.RFaroundpeak;
    end
    if isempty(cm) || ~any(cm(:))
        if ~isempty(rf)
            cm = center_mask_from_spatial(rf);
        else
            return;
        end
    end
    cent_px = nnz(cm);
    if isempty(rf) || isempty(sm)
        return;
    end
    if ~isequal(size(cm), size(rf))
        cm = imresize(cm, size(rf), 'nearest');
    end
    if ~isequal(size(sm), size(rf))
        sm = imresize(sm, size(rf), 'nearest');
    end
    centStrength = abs(sum(rf(cm), 'all'));
    surrStrength = abs(sum(rf(sm), 'all'));
    ratio = surrStrength / max(centStrength, eps);
end

function m = center_mask_from_spatial(srf)
    s = srf;
    s(~isfinite(s)) = 0;
    [peak, idxp] = max(abs(s(:)));
    if ~(peak > 0)
        m = false(size(srf));
        return;
    end
    polarity = sign(s(idxp));
    m = (polarity * s) >= (0.5 * peak);
    cc = bwconncomp(m);
    if cc.NumObjects <= 1
        return;
    end
    num = cellfun(@numel, cc.PixelIdxList);
    [~, imax] = max(num);
    m = false(size(m));
    m(cc.PixelIdxList{imax}) = true;
end

function A = pd_align(srf, theta)
    % align_and_average_matrices.m: rotate so PD points to +x, invert if the
    % (unrotated) centre is positive (ON), so every centre is negative.
    if ~isfinite(theta) || ~any(isfinite(srf(:)))
        A = nan(size(srf));
        return;
    end
    [u, v] = pol2cart(theta, 1);
    angle = atan2(v, u);
    A = imrotate(srf, rad2deg(angle), 'bilinear', 'crop');
    if mean(srf(48:52, 48:52), 'all') > 0
        A = -A;
    end
end
