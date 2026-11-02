%% Batch compute RAW dF/F DSI for all grating speeds (Sabbah vectsum, no min-max norm)
% Output: *_grating_data_max_prefnull_dff.mat
%         *_grating_data_max_prefnull_rmv_1s_dff.mat if extra_drop_sec > 0
% Use with compare_grating_resp_dff.m / compare_grating_one_speed_selected.m
%
% extra_drop_sec: after dropping initialPause, also drop this many seconds
% of motion onset before DSI (set 0 to keep the original window).

clear;

genotype = 'ko';   % 'wt' or 'ko'

% Extra seconds to drop after initialPause (motion onset). 0 = pause only.
extra_drop_sec = 1;

out_dir = '<DATA_ROOT>/gratings_speed_analysis';
switch genotype
    case 'wt'
        in_path = fullfile(out_dir, 'wt');
    case 'ko'
        in_path = fullfile(out_dir, 'ko');
    otherwise
        error('genotype must be ''wt'' or ''ko''.');
end
if extra_drop_sec > 0
    save_name = fullfile(out_dir, sprintf('%s_grating_data_max_prefnull_rmv_%gs_dff.mat', ...
        genotype, extra_drop_sec));
else
    save_name = fullfile(out_dir, sprintf('%s_grating_data_max_prefnull_dff.mat', genotype));
end

grating_speeds = [0.5 1 2 4];

DSI_thr_grating = 0.1;
DSp_thr = 0.05;

fs = 10;
num_shuff = 500;
use_raw_dff = true;

repo_root = fullfile(fileparts(mfilename('fullpath')), '..', '..');
addpath(fullfile(repo_root, 'direction_selectivity'));

%% init dataset

dataset = struct();
dataset.FOV_id = {};
dataset.retina_id = {};
dataset.chirp_dff = {};

for s = 1:numel(grating_speeds)
    tag = speed_to_tag(grating_speeds(s));
    dataset.(['DSI_grating_'         tag]) = [];
    dataset.(['DSp_grating_'          tag]) = [];
    dataset.(['is_DS_grating_'       tag]) = [];
    dataset.(['theta_grating_'       tag]) = [];
    dataset.(['vectsum_grating_'     tag]) = [];
    dataset.(['mean_grating_resp_'      tag]) = {};
    dataset.(['grating_cellactivity_' tag]) = {};
    dataset.(['avg_grating_dff_'       tag]) = [];
end

params = struct();
params.genotype         = genotype;
params.grating_speeds   = grating_speeds;
params.DSI_thr_grating  = DSI_thr_grating;
params.DSp_thr          = DSp_thr;
params.fs               = fs;
params.num_shuff        = num_shuff;
params.use_raw_dff      = use_raw_dff;
params.extra_drop_sec   = extra_drop_sec;
params.dsi_method       = 'computeDSI_raw';
params.func_dsi         = 'max';
params.type_comput      = 'prefnull';
params.source_folder    = in_path;

files = dir(fullfile(in_path, 'ds_*.mat'));
if isempty(files)
    error('No ds_*.mat files found in %s', in_path);
end
params.source_files = {files.name};

fprintf('Processing %d files | RAW DSI | extra_drop=%.3g s | speeds (cyc/s): %s\n', ...
    numel(files), extra_drop_sec, ...
    strjoin(arrayfun(@(x) num2str(x), grating_speeds, 'UniformOutput', false), ', '));
fprintf('Saving to %s\n', save_name);

for ff = 1:numel(files)

    file_path = fullfile(files(ff).folder, files(ff).name);
    S = load(file_path);
    if ~isfield(S, 'ds')
        warning('Skip %s: no variable ''ds''.', files(ff).name);
        continue;
    end
    ds = S.ds;
    responses = ds.responses;

    FOV_id = ds.dataset_id;
    if isfield(ds, 'exp_data') && isfield(ds.exp_data, 'animal_id') ...
            && isfield(ds.exp_data, 'retina')
        retina_ID = strcat(string(ds.exp_data.animal_id), "_", string(ds.exp_data.retina));
    else
        retina_ID = "";
    end

    chirp_dff_FOV = {};
    for ii = 1:numel(responses)
        if strcmpi(responses(ii).type, 'full_field_flash')
            chirp_dff_FOV = get_chirp_dff_per_cell(responses(ii));
            break;
        end
    end

    dsi_by_speed = struct();

    for ii = 1:numel(responses)
        if ~strcmpi(responses(ii).type, 'grating'), continue; end

        spd = get_grating_speed(responses(ii));
        if isnan(spd) || ~speed_matches(spd, grating_speeds), continue; end

        dff_move = trim_stationary_grating_dff(responses(ii), fs, extra_drop_sec);

        fprintf('FOV %s | grating %.4g cyc/s | computing RAW DSI...\n', string(FOV_id), spd);
        dsi_out = computeDSI_raw(dff_move, num_shuff, 'max', 'prefnull');
        dsi_out.avg_dff_raw = mean_raw_dff_per_cell(dff_move);

        fld = speed_to_struct_field(spd);
        dsi_by_speed.(fld) = dsi_out;
    end

    nCells = 0;
    for s = 1:numel(grating_speeds)
        fld = speed_to_struct_field(grating_speeds(s));
        if isfield(dsi_by_speed, fld)
            nCells = numel(dsi_by_speed.(fld).DSIs);
            break;
        end
    end
    if nCells == 0
        warning('No grating speeds found in %s — skipping.', files(ff).name);
        continue;
    end

    for cell_idx = 1:nCells
        dataset.FOV_id{end+1, 1}    = FOV_id;
        dataset.retina_id{end+1, 1} = char(retina_ID);

        for s = 1:numel(grating_speeds)
            fld = speed_to_struct_field(grating_speeds(s));
            dataset = append_grating_fields(dataset, dsi_by_speed, fld, ...
                grating_speeds(s), cell_idx, DSI_thr_grating, DSp_thr);
        end

        if numel(chirp_dff_FOV) >= cell_idx && ~isempty(chirp_dff_FOV{cell_idx})
            dataset.chirp_dff{end+1, 1} = chirp_dff_FOV{cell_idx};
        else
            dataset.chirp_dff{end+1, 1} = [];
        end
    end

    fprintf('Done %s: %d cells\n', files(ff).name, nCells);
end

params.generated_on = datestr(now);
save(save_name, 'dataset', 'params', '-v7.3');
fprintf('Saved %s\n', save_name);

%% helper functions (same as group_data_grating.m)

function tag = speed_to_tag(speed)
    tag = strrep(num2str(speed), '.', 'p');
end

function fld = speed_to_struct_field(speed)
    fld = ['s' speed_to_tag(speed)];
end

function spd = get_grating_speed(response)
    sp = response.stim_data.options.specParams;
    if isfield(sp, 'cyclesPerSecond') && ~isempty(sp.cyclesPerSecond)
        spd = sp.cyclesPerSecond;
    elseif isfield(sp, 'speed') && ~isempty(sp.speed)
        spd = sp.speed;
    else
        spd = NaN;
    end
end

function ok = speed_matches(spd, target_speeds)
    ok = any(abs(spd - target_speeds) < 1e-6);
end

function dff_move = trim_stationary_grating_dff(response, fs, extra_drop_sec)
    if nargin < 3 || isempty(extra_drop_sec)
        extra_drop_sec = 0;
    end

    dff = response.dff;
    opts = response.stim_data.options;

    if ~isfield(opts, 'specParams') || ~isfield(opts.specParams, 'initialPause')
        warning('No initialPause found — using full dff.');
        dff_move = dff;
        return;
    end

    pause_sec = opts.specParams.initialPause;
    n_pause   = round(pause_sec * fs);
    n_extra   = round(extra_drop_sec * fs);

    if isfield(opts, 'stimulus_trial_t')
        move_sec = opts.stimulus_trial_t - pause_sec;
        n_move   = round(move_sec * fs);
    else
        n_move = size(dff, 4) - n_pause;
    end

    i_start = n_pause + n_extra + 1;
    i_end   = min(n_pause + n_move, size(dff, 4));

    if i_start > size(dff, 4) || i_end < i_start
        error('Invalid grating frame window: pause=%d, extra=%d, move=%d, T=%d', ...
            n_pause, n_extra, n_move, size(dff, 4));
    end

    dff_move = dff(:, :, :, i_start:i_end);

    fprintf(['  Grating trim: dropped first %d frames (%.2f s pause)', ...
        ' + %d frames (%.2f s extra), kept %d frames\n'], ...
        n_pause, pause_sec, n_extra, extra_drop_sec, size(dff_move, 4));
end

function chirp_cell = get_chirp_dff_per_cell(response)
    dff = response.dff;
    n_cells = size(dff, 1);
    chirp_cell = cell(n_cells, 1);
    for c = 1:n_cells
        chirp_cell{c} = squeeze(dff(c, :, :));
    end
end

function dataset = append_grating_fields(dataset, dsi_by_speed, fld, speed, ...
        cell_idx, dsi_thr, dsp_thr)

    tag = speed_to_tag(speed);

    if ~isfield(dsi_by_speed, fld) || cell_idx > numel(dsi_by_speed.(fld).DSIs)
        dataset.(['DSI_grating_'         tag])(end+1, 1) = NaN;
        dataset.(['DSp_grating_'          tag])(end+1, 1) = NaN;
        dataset.(['is_DS_grating_'       tag])(end+1, 1) = false;
        dataset.(['theta_grating_'       tag])(end+1, 1) = NaN;
        dataset.(['vectsum_grating_'     tag])(end+1, 1) = NaN;
        dataset.(['mean_grating_resp_'      tag]){end+1, 1} = [];
        dataset.(['grating_cellactivity_' tag]){end+1, 1} = [];
        dataset.(['avg_grating_dff_'       tag])(end+1, 1) = NaN;
        return;
    end

    dsi = dsi_by_speed.(fld);
    is_ds = (dsi.DSIs(cell_idx) > dsi_thr) && (dsi.DSp(cell_idx) < dsp_thr);

    dataset.(['DSI_grating_'         tag])(end+1, 1) = dsi.DSIs(cell_idx);
    dataset.(['DSp_grating_'          tag])(end+1, 1) = dsi.DSp(cell_idx);
    dataset.(['is_DS_grating_'       tag])(end+1, 1) = is_ds;
    dataset.(['theta_grating_'       tag])(end+1, 1) = dsi.vecTheta(cell_idx);
    dataset.(['vectsum_grating_'     tag])(end+1, 1) = dsi.vecSum(cell_idx);

    if isfield(dsi, 'response') && size(dsi.response, 1) >= cell_idx
        dataset.(['mean_grating_resp_' tag]){end+1, 1} = dsi.response(cell_idx, :);
    else
        dataset.(['mean_grating_resp_' tag]){end+1, 1} = [];
    end

    if isfield(dsi, 'cell_activity') && size(dsi.cell_activity, 1) >= cell_idx
        dataset.(['grating_cellactivity_' tag]){end+1, 1} = dsi.cell_activity(cell_idx, :);
    else
        dataset.(['grating_cellactivity_' tag]){end+1, 1} = [];
    end

    if isfield(dsi, 'avg_dff_raw') && numel(dsi.avg_dff_raw) >= cell_idx
        dataset.(['avg_grating_dff_' tag])(end+1, 1) = dsi.avg_dff_raw(cell_idx);
    else
        dataset.(['avg_grating_dff_' tag])(end+1, 1) = NaN;
    end
end

function avg_dff = mean_raw_dff_per_cell(dff_move)
    trials_mean = squeeze(mean(dff_move, 2));
    if ismatrix(trials_mean) && size(trials_mean, 1) == 1 && ndims(dff_move) == 4
        trials_mean = reshape(trials_mean, 1, size(dff_move, 3), size(dff_move, 4));
    end
    avg_dff = mean(trials_mean, [2 3], 'omitnan');
    avg_dff = avg_dff(:);
end
