% function to group data for SACs RF, needs compute_spatiotemproal_RF.m
%
% This script:
%  - finds matching ds_*.mat and rfs_of_*.mat files in in_path
%  - ensures spatiotemporal RFs and gaussian fits are computed
%  - collects, for each "good" SAC cell across all recordings:
%       * recording ID (rec_id, from filename)
%       * split spatiotemporal RF
%       * gaussian fit properties
%       * RF centroid position (x_pos, y_pos)
%       * mean image for that recording
%       * chirp responses:
%            - chirp_data_avg : baseline-subtracted, max-normalized average trace
%            - chirp_data_rep : baseline-subtracted per-repeat traces
%  - saves everything into a single struct array `sacs_data` in save_name

% INPUTS
% in_path   = '<DATA_ROOT>/SACs_data/wt';
% save_name = '<DATA_ROOT>/SACs_data/wt_rf_grouped_data.mat';
in_path   = '<DATA_ROOT>/SACs_data/iglon5_ko';
save_name = '<DATA_ROOT>/SACs_data/ko_rf_grouped_data.mat';

% Get file lists
ds_files = dir(fullfile(in_path, 'ds_*.mat'));
rf_files = dir(fullfile(in_path, 'rfs_of_*.mat'));

%% Loop through DS files and find matching RF

% save data: one entry per cell across all recordings
sacs_data = struct( ...
    'rec_id',        {}, ...
    'mouse_id',        {}, ...
    'retina_left_right',        {}, ...
    'split_rf',      {}, ...
    'gaussian_props',{}, ...
    'x_pos',         {}, ...
    'y_pos',         {}, ...
    'chirp_data_avg',{}, ...
    'chirp_data_rep',{}, ...
    'mean_image',    {}, ...
    'is_ON',         {}, ...
    'is_OFF',        {} );

% baseline window for chirp normalisation (frames)
base_val = 18;

for i = 1:numel(ds_files)

    % Full path to DS file
    path_ds = fullfile(ds_files(i).folder, ds_files(i).name);

    % Extract recording ID from DS filename
    % Example: ds_20251210-102137.mat
    rec_id = regexp(ds_files(i).name, '\d{8}-\d{6}', 'match', 'once');

    if isempty(rec_id)
        fprintf('Skipping (cannot parse ID): %s\n', ds_files(i).name);
        continue
    end

    % Look for matching RF file
    match_idx = [];
    for j = 1:numel(rf_files)
        if contains(rf_files(j).name, rec_id)
            match_idx = j;
            break
        end
    end

    if isempty(match_idx)
        fprintf('No RF file found for %s\n', rec_id);
        continue
    end

    % Full path to matching RF file
    path_rf = fullfile(rf_files(match_idx).folder, rf_files(match_idx).name);

    fprintf('Processing recording: %s\n', rec_id);

    % load ds and rf for this recording
    Sds = load(path_ds);
    Srf = load(path_rf);

    if isfield(Sds, 'ds')
        ds = Sds.ds;
    else
        vars_ds = fieldnames(Sds);
        if numel(vars_ds) == 1
            ds = Sds.(vars_ds{1});
        else
            fprintf('File %s does not contain variable ds; skipping.\n', path_ds);
            clear Sds Srf
            continue
        end
    end

    if isfield(Srf, 'rf')
        rf = Srf.rf;
    else
        vars_rf = fieldnames(Srf);
        if numel(vars_rf) == 1
            rf = Srf.(vars_rf{1});
        else
            fprintf('File %s does not contain variable rf; skipping.\n', path_rf);
            clear Sds Srf
            continue
        end
    end
    clear Sds Srf

    if ~isfield(rf, 'split')
        compute_spatiotemporal_RF(rf,ds, path_rf); % compute spatiotemporal and save back to path_rf
        % reload updated rf
        tmp = load(path_rf, 'rf');
        if isfield(tmp, 'rf')
            rf = tmp.rf;
        end
        clear tmp
    end

    %% Clean up data and classify ON and OFF SACs RFs
    disp('Cleaning rf dataset ...')
    [good_clean, ON_Cells_bool, OFF_Cells_bool] = clean_SACs_data(ds,rf, path_rf);
    rf.good_cells = good_clean;

    %% Chirp: go into ds and get chirp / full_field_flash stimulus dF/F
    chirps = [];
    if isfield(ds, 'responses')
        resp = ds.responses;
        for jj = 1:numel(resp)
            if ~isstruct(resp(jj))
                continue;
            end
            if isfield(resp(jj), 'type') && string(resp(jj).type) == "full_field_flash" ...
                    && isfield(resp(jj), 'dff')
                chirps = resp(jj).dff;
                break
            end
        end
    end

    % normalisation (similar to other chirp scripts) if chirps were found
    chirp_byrepeat = [];
    chirp_avg = [];
    if ~isempty(chirps)
        % assume chirps is neuron x trial x time
        chirp_byrepeat = permute(chirps, [3 2 1]); % time x trial x neuron

        baseline = median(chirp_byrepeat(1:base_val,:,:), [1,2]);
        chirp_byrepeat = chirp_byrepeat - baseline;
        
        % median across trials and normalize to max 1
        chirp_avg = squeeze(median(chirp_byrepeat, 2)); % time x neuron
        norms = max(abs(chirp_avg), [], 1); % max (abs) across time
        norms(norms == 0) = 1; % avoid division by zero
        chirp_avg = chirp_avg ./ norms;
    end


    %% Append per-cell info to sacs_data
    % good cells from RF (if available)
    if isfield(rf, 'good_cells') && ~isempty(rf.good_cells)
        good_cells = rf.good_cells(:)';
    else
        if ~isempty(chirp_avg)
            good_cells = 1:size(chirp_avg, 2);
        else
            good_cells = [];
        end
    end

    n0 = numel(sacs_data);
    for kk = 1:numel(good_cells)
        idx_cell = good_cells(kk);
        ii_struct = n0 + kk;

        % recording id
        sacs_data(ii_struct).rec_id = rec_id;

         %  mouse id
        sacs_data(ii_struct).mouse_id = ds.exp_data.animal_id;

         % retina left right 
        sacs_data(ii_struct).retina_left_right = ds.exp_data.retina;

        % RF info
        if isfield(rf, 'split') && numel(rf.split) >= idx_cell
            sacs_data(ii_struct).split_rf = rf.split(idx_cell);
        else
            sacs_data(ii_struct).split_rf = [];
        end

        if isfield(rf, 'gaussianProps') && numel(rf.gaussianProps) >= idx_cell
            sacs_data(ii_struct).gaussian_props = rf.gaussianProps(idx_cell);
        else
            sacs_data(ii_struct).gaussian_props = [];
        end

        % RF centroid position
        if isfield(ds, 'centroids') && size(ds.centroids,1) >= idx_cell
            sacs_data(ii_struct).x_pos = ds.centroids(idx_cell,1);
            sacs_data(ii_struct).y_pos = ds.centroids(idx_cell,2);
        else
            sacs_data(ii_struct).x_pos = [];
            sacs_data(ii_struct).y_pos = [];
        end

        % chirp data: average trace and per-repeat traces
        if ~isempty(chirp_avg)
            sacs_data(ii_struct).chirp_data_avg = chirp_avg(:, idx_cell);
        else
            sacs_data(ii_struct).chirp_data_avg = [];
        end

        if ~isempty(chirp_byrepeat)
            % time x trial for this cell
            sacs_data(ii_struct).chirp_data_rep = squeeze(chirp_byrepeat(:,:, idx_cell));
        else
            sacs_data(ii_struct).chirp_data_rep = [];
        end

        % mean image
        if isfield(ds, 'mean_image')
            sacs_data(ii_struct).mean_image = ds.mean_image;
        else
            sacs_data(ii_struct).mean_image = [];
        end

        % ON / OFF classification from clean_SACs_data (one value per good_clean cell)
        if exist('ON_Cells_bool','var') && exist('OFF_Cells_bool','var') ...
                && numel(ON_Cells_bool) >= kk && numel(OFF_Cells_bool) >= kk
            sacs_data(ii_struct).is_ON  = logical(ON_Cells_bool(kk));
            sacs_data(ii_struct).is_OFF = logical(OFF_Cells_bool(kk));
        else
            sacs_data(ii_struct).is_ON  = [];
            sacs_data(ii_struct).is_OFF = [];
        end

    end
end

% save grouped data for all cells and recordings
save(save_name, 'sacs_data', '-v7.3');


