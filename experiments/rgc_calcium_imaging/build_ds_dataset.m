% build_ds_dataset.m
%
% RGC direction selectivity (Figure 4e-i, l-m; Extended Data Figure 11a-m). Writes
%   data/RGCs_calcium_imaging/rgc_direction_selectivity.mat
%
% Inputs (not in the repository), all precomputed by the original pipeline (retina_analysis_Matlab):
%   all_dsi_Thy1JRGECO8_5.mat / all_dsi_IGLON5_hom.mat   per recording: DSI, shuffle p (500 shuffles), PD,
%       vector sum, normalised response per direction, DS cells (DSI > 0.3, p < 0.05) and their manual
%       ON / ON-OFF classification (classify_cells.m)
%   aligned_wt2.mat / aligned_hom2.mat   ROI positions and DS preferred-direction vectors in retinal
%       coordinates (optic nerve at 0,0; S-opsin orientation), made by display_sopsin_aligned_ds_responses.m
%   ds_thy1jrgeco8_5_ctr.mat / all_ds_IGLON5_hom.mat   dF/F of every ROI to the moving bar
%   ds_<recording>.mat / dsi_<recording>.mat of the example recordings (mean image, ROI centroids)
%   fov_retina_map.csv (written by build_chirp_dataset.m)
%
% Run from MATLAB:  run('experiments/rgc_calcium_imaging/build_ds_dataset.m')

clear;
D = env_or('IGLON5_DATA_RETINA', '/path/to/data_retina');
in.WT = struct('dsi', fullfile(D, 'thy1jrgeco8.5/dsi/grouped_data/all_dsi_Thy1JRGECO8_5.mat'), ...
               'dsi_alt', fullfile(D, 'thy1jrgeco8.5/dsi/grouped_data/dsi_Thy1_jrgeco8_5_wt.mat'), ...
               'ds', fullfile(D, 'thy1jrgeco8.5/ds/grouped_data/ds_thy1jrgeco8_5_ctr.mat'), ...
               'aligned', fullfile(D, 'aligned_dataset/aligned_wt2.mat'), 'aligned_var', 'data_wt', ...
               'fov_dir', fullfile(D, 'thy1jrgeco8.5'), 'example', '20231222-162812', ...
               'example_cells', [9 2 5 8], 'example_ed11', 145);
in.KO = struct('dsi', fullfile(D, 'thyjrgeco8.5_iglon5_hom/dsi/grouped_data/all_dsi_IGLON5_hom.mat'), ...
               'dsi_alt', '', ...
               'ds', fullfile(D, 'thyjrgeco8.5_iglon5_hom/ds/grouped_data/all_ds_IGLON5_hom.mat'), ...
               'aligned', fullfile(D, 'aligned_dataset/aligned_hom2.mat'), 'aligned_var', 'data_hom', ...
               'fov_dir', fullfile(D, 'thyjrgeco8.5_iglon5_hom'), 'example', '20240618-130729', ...
               'example_cells', [], 'example_ed11', 237);
BAR_SPEED = 200;          % px/s = 500 um/s (2.5 um/px)
N_KMEANS_SEEDS = 100;

repo_dir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_dir = fullfile(repo_dir, 'data', 'RGCs_calcium_imaging');
fov_map = readtable(fullfile(out_dir, 'fov_retina_map.csv'), 'TextType', 'char');

cells = struct('genotype', {{}}, 'fov', [], 'recording_id', {{}}, 'retina', [], 'retina_id', {{}}, 'roi', [], ...
    'dsi', [], 'dsp', [], 'pd', [], 'theta', [], 'vecsum', [], 'is_ds', [], 'ds_type', {{}}, ...
    'aligned', [], 'x_ret', [], 'y_ret', [], 'u_ret', [], 'v_ret', [], 'pd_group', [], 'pd_group_stability', []);
maps = struct('resp_norm', [], 'mean_dff', []);
examples = struct();
info_checks = {};

for g = {'WT', 'KO'}
    G = g{1};
    P = in.(G);
    dsi = load(P.dsi).data;
    m = fov_map(strcmp(fov_map.genotype, G), :);
    assert(numel(dsi) == height(m), '%s: %d recordings in dsi file, %d in map', G, numel(dsi), height(m));
    if ~isempty(P.dsi_alt)       % ED11 j-m used the other WT dsi file: check it holds the same values
        alt = load(P.dsi_alt).data;
        same = all(arrayfun(@(k) isequaln(alt(k).DSIs, dsi(k).DSIs) && isequaln(alt(k).DSp, dsi(k).DSp) ...
            && isequaln(alt(k).idx_above_thr, dsi(k).idx_above_thr), 1:numel(dsi)));
        info_checks{end + 1} = sprintf('%s: dsi_Thy1_jrgeco8_5_wt.mat identical DSI/DSp/DS cells: %d', G, same); %#ok<AGROW>
        clear alt
    end

    % --- raw dF/F per direction (mean over repeats and time), all ROIs
    ds = load(P.ds).data;
    assert(numel(ds) == numel(dsi), '%s: ds and dsi recordings differ', G);
    mean_dff = cell(numel(ds), 1);
    for k = 1:numel(ds)
        resp = ds(k).responses;
        bars = find(strcmp({resp.type}, 'big_bar'));
        jj = bars(arrayfun(@(b) resp(b).stim_data.options.specParams.speed == BAR_SPEED, bars));
        assert(numel(jj) == 1, '%s rec %d: %d bar responses at %d px/s', G, k, numel(jj), BAR_SPEED);
        dff = resp(jj).dff;                                  % ROI x repeat x direction x frame
        assert(size(dff, 1) == numel(dsi(k).DSIs), '%s rec %d: ROI count mismatch', G, k);
        mean_dff{k} = squeeze(mean(mean(dff, 2), 4));        % ROI x direction
        if strcmp(m.recording_id{k}, P.example)
            ex_dff = dff;                                     % keep example recording traces
        end
        if k == 1
            ex_ed11_dff = {};                                 % ED11 j example: k-th DS cell over all recordings
        end
        ex_ed11_dff{k} = dff(dsi(k).idx_above_thr, :, :, :); %#ok<AGROW>
    end
    clear ds

    % --- aligned coordinates: match aligned recordings to the full list by ROI counts
    A = load(P.aligned).(P.aligned_var);
    n_roi = arrayfun(@(k) numel(dsi(k).DSIs), (1:numel(dsi))');
    n_ds = arrayfun(@(k) numel(dsi(k).idx_above_thr), (1:numel(dsi))');
    has_al = match_recordings(n_roi, A.FOV_idx_all(:), n_ds, A.FOV_idx(:));
    info_checks{end + 1} = sprintf('%s: %d / %d recordings aligned (missing: %s)', G, sum(has_al), numel(has_al), ...
        strjoin(m.recording_id(~has_al)', ', ')); %#ok<AGROW>

    % --- per ROI table
    pos_all = 0; pos_ds = 0; ds_count = 0;
    n0 = numel(cells.fov);
    for k = 1:numel(dsi)
        n = n_roi(k);
        ds_idx = dsi(k).idx_above_thr(:);
        type = repmat({''}, n, 1);
        type(ds_idx) = {'unclassified'};
        type(ds_idx(dsi(k).aligned_ds.on_idxs)) = {'ON'};
        type(ds_idx(dsi(k).aligned_ds.on_off_idxs)) = {'ON-OFF'};
        is_ds = false(n, 1); is_ds(ds_idx) = true;
        xr = nan(n, 1); yr = nan(n, 1); ur = nan(n, 1); vr = nan(n, 1);
        if has_al(k)
            xr = A.x_all(pos_all + (1:n)); yr = A.y_all(pos_all + (1:n));
            ur(ds_idx) = A.u(pos_ds + (1:n_ds(k))); vr(ds_idx) = A.v(pos_ds + (1:n_ds(k)));
            assert(max(abs(A.DSI_val(pos_ds + (1:n_ds(k))) - dsi(k).DSIs(ds_idx))) < 1e-12, ...
                '%s rec %d: aligned DSI does not match', G, k);
            pos_all = pos_all + n; pos_ds = pos_ds + n_ds(k);
        end
        cells.genotype = [cells.genotype; repmat({G}, n, 1)];
        cells.fov = [cells.fov; repmat(k, n, 1)];
        cells.recording_id = [cells.recording_id; repmat(m.recording_id(k), n, 1)];
        cells.retina = [cells.retina; repmat(m.retina(k), n, 1)];
        cells.retina_id = [cells.retina_id; repmat(m.retina_id(k), n, 1)];
        cells.roi = [cells.roi; (1:n)'];
        cells.dsi = [cells.dsi; dsi(k).DSIs(:)];
        cells.dsp = [cells.dsp; dsi(k).DSp(:)];
        cells.pd = [cells.pd; dsi(k).PDs(:)];
        cells.theta = [cells.theta; dsi(k).vecTheta(:)];
        cells.vecsum = [cells.vecsum; dsi(k).vecSum(:)];
        cells.is_ds = [cells.is_ds; is_ds];
        cells.ds_type = [cells.ds_type; type];
        cells.aligned = [cells.aligned; repmat(has_al(k), n, 1)];
        cells.x_ret = [cells.x_ret; xr]; cells.y_ret = [cells.y_ret; yr];
        cells.u_ret = [cells.u_ret; ur]; cells.v_ret = [cells.v_ret; vr];
        maps.resp_norm = [maps.resp_norm; dsi(k).response];
        maps.mean_dff = [maps.mean_dff; mean_dff{k}];
        ds_count = ds_count + n_ds(k);
    end
    assert(pos_ds == numel(A.DSI_val) && pos_all == numel(A.x_all), '%s: aligned rows not all used', G);
    rows = n0 + (1:(numel(cells.fov) - n0))';
    % ON / ON-OFF labels must match the aligned file
    al_rows = rows(cells.is_ds(rows) & cells.aligned(rows));
    assert(isequal(find(strcmp(cells.ds_type(al_rows), 'ON')), A.on_idx(:)) && ...
           isequal(find(strcmp(cells.ds_type(al_rows), 'ON-OFF')), A.on_off_idx(:)), '%s: ON/ON-OFF mismatch', G);

    % --- PD groups (Fig 4g-h, ED11 b-g): clusterDS as in fig_dsi_aligned_scripts.m, seeded
    theta_al = atan2(cells.v_ret(al_rows), cells.u_ret(al_rows));
    labels = nan(numel(al_rows), N_KMEANS_SEEDS);
    for s = 1:N_KMEANS_SEEDS
        rng(s - 1);
        labels(:, s) = cardinal_groups(theta_al, cells.u_ret(al_rows), cells.v_ret(al_rows));
    end
    grp = labels(:, 1);                                   % seed 0
    cells.pd_group = [cells.pd_group; nan(numel(rows), 1)];
    cells.pd_group(al_rows) = grp;
    cells.pd_group_stability = [cells.pd_group_stability; nan(numel(rows), 1)];
    cells.pd_group_stability(al_rows) = mean(labels == grp, 2);   % fraction of seeds giving the same group
    info_checks{end + 1} = sprintf('%s: PD groups: %.1f%% of cells same group in all %d seeds', G, ...
        100 * mean(all(labels == grp, 2)), N_KMEANS_SEEDS); %#ok<AGROW>

    % --- example recording (Fig 4e-f)
    k_ex = find(strcmp(m.recording_id, P.example));
    S1 = load(fullfile(P.fov_dir, 'ds', ['ds_' P.example '.mat'])).ds;
    ex = struct();
    ex.recording_id = P.example;
    ex.mean_image = single(S1.mean_image);
    ex.centroids = S1.centroids;                              % px, all ROIs (x, y)
    ex.ds_roi = dsi(k_ex).idx_above_thr(:);
    ex.on_off_roi = ex.ds_roi(dsi(k_ex).aligned_ds.on_off_idxs);
    ex.on_off_activity = single(dsi(k_ex).aligned_ds.aligned_average_responses_on_off);   % [ON-OFF cell x 960]
    ex.u_aligned_ds = S1.alignment.u_Aligned_ds(:);
    ex.v_aligned_ds = S1.alignment.v_Aligned_ds(:);
    ex.angles = dsi(k_ex).angles;
    if ~isempty(P.example_cells)          % Fig 4e example traces: candidates n_neu in fig1_scripts.m
        d_ex = dsi(k_ex).DSIs(ex.ds_roi);
        cand = ex.ds_roi(d_ex > 0.4 & d_ex < 0.5);
        ex.trace_roi = cand(P.example_cells);
        ex.trace_dff = single(ex_dff(ex.trace_roi, :, :, :));   % cell x repeat x direction x frame
    end
    % ED11 j-k example: the n-th DS cell over all recordings (not_norm_polarplot.m)
    n_fr = min(cellfun(@(x) size(x, 4), ex_ed11_dff));   % recordings differ in length: crop to the shortest
    all_ds = cellfun(@(x) x(:, :, :, 1:n_fr), ex_ed11_dff, 'UniformOutput', false);
    all_ds = cat(1, all_ds{:});
    ds_rows = rows(logical(cells.is_ds(rows)));
    ex.ed11_cell_row = ds_rows(P.example_ed11);               % 1-based row in "cells"
    ex.ed11_dff = single(squeeze(all_ds(P.example_ed11, :, :, :)));   % repeat x direction x frame
    examples.(G) = ex;
    fprintf('%s: %d ROIs, %d DS, %d recordings\n', G, numel(rows), ds_count, numel(dsi));
    clear dsi A S1 all_ds ex_ed11_dff ex_dff
end

info = struct();
info.description = ['RGC direction selectivity to a moving bar (500 um/s, 8 directions, 4 repeats); Thy1-jRGECO1a, ' ...
    'Iglon5 WT and KO. One row of "cells" per ROI; rows of "maps" are the same ROIs.'];
info.cells = ['genotype, fov, recording_id, retina, retina_id, roi (index in the recording), dsi, dsp (shuffle p, ' ...
    '500 shuffles), pd (preferred direction, rad, stimulus coordinates), theta / vecsum (vector-sum angle and ' ...
    'length), is_ds (DSI > 0.3 and p < 0.05), ds_type (ON, ON-OFF or unclassified; manual), aligned (recording ' ...
    'aligned to retinal coordinates), x_ret / y_ret (position, aligned px: 1000 = 1 mm, optic nerve at 0, y down = ' ...
    'ventral), u_ret / v_ret (PD vector of DS cells in retinal coordinates), pd_group (1 nasal, 2 dorsal, ' ...
    '3 temporal, 4 ventral: k-means on the PD as clusterDS.m, seed 0), pd_group_stability (fraction of 100 seeds ' ...
    'giving the same group)'];
info.maps = ['resp_norm [cell x direction]: normalised response (computeDSI); mean_dff [cell x direction]: dF/F ' ...
    'averaged over repeats and frames. Direction order = examples.WT.angles.'];
info.examples = ['Example recordings of Figure 4e-f (mean image, ROI centroids, DS / ON-OFF ROIs, PD-aligned ' ...
    'ON-OFF responses, PD vectors, dF/F of the candidate example cells) and the Extended Data Figure 11j example ' ...
    'cell (ed11_cell_row, ed11_dff).'];
info.checks = strjoin(info_checks, ' | ');
disp(info.checks);

save(fullfile(out_dir, 'rgc_direction_selectivity.mat'), 'info', 'cells', 'maps', 'examples', '-v7');
dd = dir(fullfile(out_dir, 'rgc_direction_selectivity.mat'));
fprintf('Saved rgc_direction_selectivity.mat (%.1f MB)\n', dd.bytes / 1e6);

%% ---------------------------------------------------------------- local functions

function has_al = match_recordings(n_roi, al_roi, n_ds, al_ds)
    % aligned recordings are a subset of all recordings, in the same order
    has_al = false(numel(n_roi), 1);
    j = 1;
    for k = 1:numel(n_roi)
        if j <= numel(al_roi) && n_roi(k) == al_roi(j) && n_ds(k) == al_ds(j)
            has_al(k) = true;
            j = j + 1;
        end
    end
    assert(j == numel(al_roi) + 1, 'could not match aligned recordings');
end

function grp = cardinal_groups(theta, u, v)
    % clusterDS.m (k-means k = 2..4 on the unit PD vectors, k chosen by silhouette) followed by the
    % cluster -> cardinal direction assignment of fig_dsi_aligned_scripts.m
    [x, y] = pol2cart(theta, ones(numel(theta), 1));
    clusters = nan(numel(x), 3);
    for k = 2:4
        clusters(:, k - 1) = kmeans([x, y], k);
    end
    ev = evalclusters([x, y], clusters, 'silhouette');
    idx = clusters(:, ev.OptimalK - 1);
    cardinal = deg2rad([0, 90, 180, 270]);
    nk = max(idx);
    means = zeros(nk, 1);
    for k = 1:nk
        means(k) = mod(atan2(mean(v(idx == k)), mean(u(idx == k))), 2 * pi);
    end
    assigned = false(4, 1);
    map = zeros(nk, 1);
    for k = 1:nk
        dist = abs(angle(exp(1i * (means(k) - cardinal))));
        dist(assigned) = Inf;
        [~, c] = min(dist);
        map(k) = c;
        assigned(c) = true;
    end
    grp = map(idx);
end

function v = env_or(name, default)
    v = getenv(name);
    if isempty(v), v = default; end
end
