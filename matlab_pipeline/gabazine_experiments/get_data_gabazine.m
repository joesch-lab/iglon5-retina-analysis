% get_data_gabazine.m
%
% Group gabazine FOV data (one saved file per recording / date stamp).
% Needs compute_spatiotemporal_RF.m for RF split + gaussian fit.
%
% For each ds_*.mat in in_path:
%   - match rfs_of_*.mat if present (split + gaussianProps)
%   - chirp / full_field_flash dF/F if present
%   - bar DSI + bar cell activity if big_bar is in ds.responses
%   - save fov_data as gabazine_fov_YYYYMMDD-HHMMSS.mat
%
% Does not use SAC-specific ROI cleaning.

clear;

%% Paths / params
in_path  = '<DATA_ROOT>/gabazine experiment/after_projector_change/wt/retina5';
out_dir  = fullfile(in_path, 'grouped_fov');

DSI_thr = 0.3;
DSp_thr = 0.05;
num_shuff = 200;
bar_speed = 200;          % px/s; if missing, first big_bar in the file is used
func_dsi_bar = 'max';
type_comput_bar = 'prefnull';
base_val = 18;            % chirp baseline frames

this_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(this_dir);
addpath(fullfile(repo_root, 'direction_selectivity'));
addpath(fullfile(repo_root, 'SACs analysis', 'group_and_clean_data'));
addpath('<REPO_ROOT>/analysis_retina_from_Div');
addpath('<REPO_ROOT>/analysis_retina_from_Div/RFAnalysis');
addpath('<REPO_ROOT>/retina-analysis/gaussian_mixture');

if ~isfolder(out_dir)
    mkdir(out_dir);
end

ds_files = dir(fullfile(in_path, 'ds_*.mat'));
rf_files = dir(fullfile(in_path, 'rfs_of_*.mat'));
dsi_files = dir(fullfile(in_path, 'dsi_*.mat'));

if isempty(ds_files)
    error('No ds_*.mat files in %s', in_path);
end

fprintf('Found %d ds files in %s\n', numel(ds_files), in_path);

%% Loop FOVs
for i = 1:numel(ds_files)
    path_ds = fullfile(ds_files(i).folder, ds_files(i).name);
    rec_id = regexp(ds_files(i).name, '\d{8}-\d{6}', 'match', 'once');
    if isempty(rec_id)
        fprintf('Skipping (cannot parse date stamp): %s\n', ds_files(i).name);
        continue;
    end

    fprintf('\n=== FOV %s (%d/%d) ===\n', rec_id, i, numel(ds_files));
    fprintf('  Loading %s ...\n', ds_files(i).name);
    drawnow;

    path_rf = match_file_by_stamp(rf_files, rec_id);
    path_dsi = match_file_by_stamp(dsi_files, rec_id);

    ds = load_named_struct(path_ds, 'ds');
    n_ds_cells = 0;
    if isfield(ds, 'centroids')
        n_ds_cells = size(ds.centroids, 1);
    end
    fprintf('  Loaded ds (%d ROIs)\n', n_ds_cells);

    rf = [];
    if ~isempty(path_rf)
        fprintf('  Loading RF: %s ...\n', path_rf);
        drawnow;
        rf = load_named_struct(path_rf, 'rf');
        n_rf = 0;
        if isfield(rf, 'filter')
            n_rf = size(rf.filter, 1);
        end
        fprintf('  Loaded rf (%d filters) | split=%d | gaussianProps=%d\n', ...
            n_rf, isfield(rf, 'split') && ~isempty(rf.split), ...
            isfield(rf, 'gaussianProps') && ~isempty(rf.gaussianProps));
        rf = ensure_rf_processed(rf, ds, path_rf);
    else
        fprintf('  No RF file for %s\n', rec_id);
    end

    stim_types = {};
    if isfield(ds, 'responses') && ~isempty(ds.responses)
        stim_types = unique({ds.responses.type});
    end
    fprintf('  Stimuli: %s\n', strjoin(string(stim_types), ', '));

    [chirp_avg, chirp_byrepeat] = extract_chirp(ds, base_val);
    if isempty(chirp_avg)
        fprintf('  No chirp / full_field_flash\n');
    else
        fprintf('  Chirp: %d cells\n', size(chirp_avg, 2));
    end

    dsi_bar = [];
    bar_speed_used = NaN;
    [bar_dff, bar_speed_used] = extract_bar_dff(ds, bar_speed);
    if isempty(bar_dff)
        fprintf('  No big_bar stimulus — skipping bar DSI / activity\n');
    else
        fprintf('  Bar dF/F: %d cells, %d trials, %d dirs, %d frames @ %g px/s\n', ...
            size(bar_dff, 1), size(bar_dff, 2), size(bar_dff, 3), size(bar_dff, 4), bar_speed_used);
    end

    if ~isempty(path_dsi)
        dsi_bar = try_load_dsi(path_dsi);
        if ~isempty(dsi_bar)
            fprintf('  Loaded existing DSI file\n');
        end
    end
    if isempty(dsi_bar) && ~isempty(bar_dff)
        fprintf('  Computing bar DSI (shuffles=%d) ...\n', num_shuff);
        drawnow;
        dsi_bar = compute_bar_dsi(bar_dff, num_shuff, func_dsi_bar, type_comput_bar);
        if ~isempty(dsi_bar)
            fprintf('  Computed bar DSI @ %g px/s\n', bar_speed_used);
            close_dsi_figs();
        end
    end

    fprintf('  Assembling per-cell struct ...\n');
    drawnow;

    n_cells = infer_n_cells(ds, rf, chirp_avg, dsi_bar, bar_dff);
    cells = repmat(empty_cell_struct(), n_cells, 1);

    for k = 1:n_cells
        cells(k).roi_idx = k;
        cells(k).rec_id = rec_id;

        if isfield(ds, 'centroids') && size(ds.centroids, 1) >= k
            cells(k).x_pos = ds.centroids(k, 1);
            cells(k).y_pos = ds.centroids(k, 2);
        end

        if ~isempty(rf) && isfield(rf, 'split') && numel(rf.split) >= k
            cells(k).split_rf = rf.split(k);
        end
        if ~isempty(rf) && isfield(rf, 'gaussianProps') && numel(rf.gaussianProps) >= k
            g = rf.gaussianProps(k);
            cells(k).gaussian_props = g;
            if isfield(g, 'peak2noise_log') && ~isempty(g.peak2noise_log)
                cells(k).snr = g.peak2noise_log;
            elseif isfield(g, 'peak2noise') && ~isempty(g.peak2noise)
                cells(k).snr = 10 * log10(max(double(g.peak2noise), eps));
            end
        end

        if ~isempty(chirp_avg) && size(chirp_avg, 2) >= k
            cells(k).chirp_data_avg = chirp_avg(:, k);
        end
        if ~isempty(chirp_byrepeat) && size(chirp_byrepeat, 3) >= k
            cells(k).chirp_data_rep = squeeze(chirp_byrepeat(:, :, k));
        end

        cells(k) = fill_dsi_fields(cells(k), dsi_bar, k, DSI_thr, DSp_thr);

        if ~isempty(dsi_bar) && isfield(dsi_bar, 'cell_activity') ...
                && size(dsi_bar.cell_activity, 1) >= k
            cells(k).bar_cell_activity = dsi_bar.cell_activity(k, :);
        end
        if ~isempty(dsi_bar) && isfield(dsi_bar, 'response') ...
                && size(dsi_bar.response, 1) >= k
            cells(k).bar_response = dsi_bar.response(k, :);
        end
        if ~isempty(bar_dff) && size(bar_dff, 1) >= k
            cells(k).bar_dff = squeeze(bar_dff(k, :, :, :)); % trial x dir x time
        end
    end

    fov_data = struct();
    fov_data.rec_id = rec_id;
    fov_data.date = rec_id(1:8);
    fov_data.n_cells = n_cells;
    fov_data.stim_types = stim_types;
    fov_data.bar_speed = bar_speed_used;
    fov_data.DSI_thr = DSI_thr;
    fov_data.DSp_thr = DSp_thr;
    fov_data.path_ds = path_ds;
    fov_data.path_rf = path_rf;
    fov_data.cells = cells;

    if isfield(ds, 'exp_data')
        if isfield(ds.exp_data, 'animal_id')
            fov_data.mouse_id = ds.exp_data.animal_id;
        end
        if isfield(ds.exp_data, 'retina')
            fov_data.retina = ds.exp_data.retina;
        end
    end
    if isfield(ds, 'mean_image')
        fov_data.mean_image = ds.mean_image;
    end
    if ~isempty(rf) && isfield(rf, 'good_cells')
        fov_data.rf_good_cells = rf.good_cells;
    end
    if ~isempty(dsi_bar)
        fov_data.n_ds_bar = sum([cells.is_ds]);
        if isfield(dsi_bar, 'angles')
            fov_data.bar_angles = dsi_bar.angles;
        end
    end

    save_name = fullfile(out_dir, sprintf('gabazine_fov_%s.mat', rec_id));
    save(save_name, 'fov_data', '-v7.3');
    fprintf('  Saved %s  (%d cells)\n', save_name, n_cells);
end

fprintf('\nDone. Per-FOV files in %s\n', out_dir);

%% ===================== local functions =====================

function path_out = match_file_by_stamp(files, rec_id)
    path_out = '';
    for j = 1:numel(files)
        if contains(files(j).name, rec_id)
            path_out = fullfile(files(j).folder, files(j).name);
            return;
        end
    end
end

function s = load_named_struct(path_file, expected_name)
    S = load(path_file);
    if isfield(S, expected_name)
        s = S.(expected_name);
        return;
    end
    fn = fieldnames(S);
    if numel(fn) == 1
        s = S.(fn{1});
    else
        error('%s does not contain variable %s', path_file, expected_name);
    end
end

function rf = ensure_rf_processed(rf, ds, path_rf)
    need_gauss = ~isfield(rf, 'gaussianProps') || isempty(rf.gaussianProps) ...
        || ~isfield(rf.gaussianProps, 'peak2noise');
    need_split = ~isfield(rf, 'split') || isempty(rf.split);
    n_rf = 0;
    if isfield(rf, 'filter')
        n_rf = size(rf.filter, 1);
    end

    if ~need_gauss && ~need_split
        fprintf('  RF already has split + gaussianProps — skip recompute (%d cells)\n', n_rf);
        return;
    end

    if need_gauss && exist('RF_gaussian_mixture', 'file') == 2
        fprintf('  Computing gaussian mixture for %d cells...\n', n_rf);
        drawnow;
        t0 = tic;
        rf.gaussianProps = RF_gaussian_mixture(rf);
        fprintf('  Gaussian mixture finished in %.1f s\n', toc(t0));
        fprintf('  Saving rf after gaussian fit ...\n');
        drawnow;
        save(path_rf, 'rf', '-v7.3');
        need_gauss = false;
    elseif need_gauss
        fprintf('  WARNING: RF_gaussian_mixture not on path — cannot fit\n');
    end

    if ~need_split && ~need_gauss
        return;
    end

    if exist('compute_spatiotemporal_RF', 'file') == 2
        fprintf('  Running compute_spatiotemporal_RF (split/good_cells, no figures)...\n');
        drawnow;
        t0 = tic;
        compute_spatiotemporal_RF(rf, ds, path_rf, false);
        fprintf('  compute_spatiotemporal_RF finished in %.1f s\n', toc(t0));
        tmp = load(path_rf);
        if isfield(tmp, 'rf')
            rf = tmp.rf;
        end
        return;
    end

    if need_split && exist('batchsplit_spatiotemporal', 'file') == 2
        fprintf('  batchsplit_spatiotemporal for %d cells...\n', n_rf);
        drawnow;
        rf.split = batchsplit_spatiotemporal(rf);
        save(path_rf, 'rf', '-v7.3');
    end
end

function [chirp_avg, chirp_byrepeat] = extract_chirp(ds, base_val)
    chirp_avg = [];
    chirp_byrepeat = [];
    chirps = [];
    if ~isfield(ds, 'responses')
        return;
    end
    resp = ds.responses;
    for jj = 1:numel(resp)
        if ~isstruct(resp(jj)) || ~isfield(resp(jj), 'type') || ~isfield(resp(jj), 'dff')
            continue;
        end
        type_str = lower(string(resp(jj).type));
        is_chirp = contains(type_str, 'chirp') || strcmpi(type_str, 'full_field_flash');
        if is_chirp
            chirps = resp(jj).dff;
            break;
        end
    end
    if isempty(chirps)
        return;
    end

    % neuron x trial x time -> time x trial x neuron
    chirp_byrepeat = permute(chirps, [3 2 1]);
    n_t = size(chirp_byrepeat, 1);
    n_base = min(base_val, n_t);
    baseline = median(chirp_byrepeat(1:n_base, :, :), [1, 2]);
    chirp_byrepeat = chirp_byrepeat - baseline;
    chirp_avg = squeeze(median(chirp_byrepeat, 2));
    if isvector(chirp_avg)
        chirp_avg = chirp_avg(:);
    end
    norms = max(abs(chirp_avg), [], 1);
    norms(norms == 0) = 1;
    chirp_avg = chirp_avg ./ norms;
end

function [bar_dff, speed_used] = extract_bar_dff(ds, want_speed)
    bar_dff = [];
    speed_used = NaN;
    if ~isfield(ds, 'responses')
        return;
    end
    idx_all = find(strcmp({ds.responses.type}, 'big_bar'));
    if isempty(idx_all)
        return;
    end
    speeds_found = [];
    for ii = 1:numel(idx_all)
        i_index = idx_all(ii);
        spd = NaN;
        try
            spd = ds.responses(i_index).stim_data.options.specParams.speed;
        catch
        end
        speeds_found(end + 1) = spd; %#ok<AGROW>
        if isempty(want_speed) || (~isnan(spd) && spd == want_speed)
            bar_dff = ds.responses(i_index).dff;
            speed_used = spd;
            return;
        end
    end
    bar_dff = ds.responses(idx_all(1)).dff;
    speed_used = speeds_found(1);
    fprintf('  big_bar @ %g px/s not found; using %g\n', want_speed, speed_used);
end

function dsi = compute_bar_dsi(data_dff, n_shuff, func_dsi, type_comput)
    dsi = [];
    if isempty(data_dff) || exist('computeDSI', 'file') ~= 2
        return;
    end
    n_neu = size(data_dff, 1);
    n_tr = size(data_dff, 2);
    n_dir = size(data_dff, 3);
    n_t = size(data_dff, 4);
    fprintf('    computeDSI big_bar: %d cells, %d trials, %d dirs, %d frames, %d shuffles (parfor — pool start can be silent)\n', ...
        n_neu, n_tr, n_dir, n_t, n_shuff);
    drawnow;
    t0 = tic;
    dsi = computeDSI(data_dff, n_shuff, func_dsi, type_comput);
    fprintf('    computeDSI big_bar done in %.1f s\n', toc(t0));
    drawnow;
end

function dsi = try_load_dsi(path_dsi)
    dsi = [];
    try
        S = load(path_dsi);
    catch
        return;
    end
    if isfield(S, 'dsi')
        dsi = S.dsi;
        return;
    end
    fn = fieldnames(S);
    for k = 1:numel(fn)
        v = S.(fn{k});
        if isstruct(v) && isfield(v, 'DSIs')
            dsi = v;
            return;
        end
    end
end

function n = infer_n_cells(ds, rf, chirp_avg, dsi_bar, bar_dff)
    n = 0;
    if isfield(ds, 'centroids')
        n = max(n, size(ds.centroids, 1));
    end
    if ~isempty(rf) && isfield(rf, 'filter')
        n = max(n, size(rf.filter, 1));
    end
    if ~isempty(chirp_avg)
        n = max(n, size(chirp_avg, 2));
    end
    if ~isempty(dsi_bar) && isfield(dsi_bar, 'DSIs')
        n = max(n, numel(dsi_bar.DSIs));
    end
    if ~isempty(bar_dff)
        n = max(n, size(bar_dff, 1));
    end
end

function s = empty_cell_struct()
    s = struct( ...
        'roi_idx', [], ...
        'rec_id', '', ...
        'x_pos', [], 'y_pos', [], ...
        'split_rf', [], ...
        'gaussian_props', [], ...
        'snr', [], ...
        'chirp_data_avg', [], ...
        'chirp_data_rep', [], ...
        'DSI', [], 'DSp', [], 'PDs', [], 'vecTheta', [], 'vecSum', [], 'is_ds', false, ...
        'bar_cell_activity', [], ...
        'bar_response', [], ...
        'bar_dff', []);
end

function s = fill_dsi_fields(s, dsi, k, dsi_thr, dsp_thr)
    if isempty(dsi) || ~isfield(dsi, 'DSIs') || numel(dsi.DSIs) < k
        return;
    end
    s.DSI = dsi.DSIs(k);
    if isfield(dsi, 'DSp'), s.DSp = dsi.DSp(k); end
    if isfield(dsi, 'PDs'), s.PDs = dsi.PDs(k); end
    if isfield(dsi, 'vecTheta'), s.vecTheta = dsi.vecTheta(k); end
    if isfield(dsi, 'vecSum'), s.vecSum = dsi.vecSum(k); end

    is_ds = false;
    if isfield(dsi, 'DSp') && numel(dsi.DSp) >= k
        is_ds = dsi.DSp(k) < dsp_thr & dsi.DSIs(k) > dsi_thr ...
            & isfinite(dsi.DSIs(k)) & isfinite(dsi.DSp(k));
    end
    s.is_ds = logical(is_ds);
end

function close_dsi_figs()
    % computeDSI opens diagnostic figures; close them in batch mode
    figs = findall(0, 'Type', 'figure');
    for f = 1:numel(figs)
        ttl = get(figs(f), 'Name');
        if isempty(ttl)
            try
                ax = get(figs(f), 'CurrentAxes');
                if ~isempty(ax)
                    ttl = ax.Title.String;
                end
            catch
            end
        end
        ttl = string(ttl);
        if contains(ttl, 'DSI', 'IgnoreCase', true) || contains(ttl, 'Activity of all cells')
            close(figs(f));
        end
    end
end
