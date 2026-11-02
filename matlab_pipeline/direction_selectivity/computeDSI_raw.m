function dsi = computeDSI_raw(data, n_shuff, func, type_comput)
%COMPUTEDSI_RAW Compute DSI on raw dF/F (no per-cell min-max normalization).
%
% Same interface as computeDSI. Use for grating / not-normalized analyses
% (cf. not_norm_polarplot.m for bars).

Nneuron = size(data, 1);
Ntrials = size(data, 2);
Ndirection = size(data, 3);

angles = direction_angles(Ndirection);



if strcmp(func, 'max')
    % Raw data — no normalization
    trials_mean = squeeze(mean(data, 2)); % neuron x direction x time
    response = max(trials_mean, [], 3);
elseif strcmp(func, 'mean')
     % Raw data — no normalization
    trials_mean = squeeze(mean(data, 2)); % neuron x direction x time
    response = mean(trials_mean, 3);
elseif strcmp(func, 'median')
    response_max = max(data, [], 4);   % neuron x trial x direction
    response = median(response_max, 2);     % neuron x direction

else
    error('func must be ''mean'' or ''max''. or ''median''');
end

if strcmp(type_comput, 'prefnull')
    [DSIs, PDs, vecTheta, vecSum] = getDSI_diff_sum(response, Nneuron, Ndirection, angles);
elseif strcmp(type_comput, 'vectsum')
    [DSIs, PDs, vecTheta, vecSum] = get_DSI_vect(response, angles);
else
    error('type_comput must be ''prefnull'' or ''vectsum''.');
end

%% Permutation test (shuffle directions on raw data)
shuff_DSIs = nan(numel(DSIs), n_shuff);

parfor shuff = 1:n_shuff
    shuff_data = data;
    for neuron = 1:Nneuron
        for trial = 1:size(shuff_data, 2)
            shuff_data(neuron, trial, :, :) = shuff_data(neuron, trial, randperm(Ndirection), :);
        end
    end
    
    if strcmp(func, 'max')
        t_mean = squeeze(mean(shuff_data, 2));
        response_shuff = max(t_mean, [], 3);
    elseif strcmp(func, 'mean')
        t_mean = squeeze(mean(shuff_data, 2));
        response_shuff = mean(t_mean, 3);
    elseif strcmp(func, 'median')
        % max per trial, then median across trials (no trial-mean first)
        response_max_shuff = max(shuff_data, [], 4);  % neuron x trial x direction
        response_shuff = median(response_max_shuff, 2); % neuron x direction
    end
    if strcmp(type_comput, 'prefnull')
        [DSIs_shuff, ~] = getDSI_diff_sum(response_shuff, Nneuron, Ndirection, angles);
    else
        [DSIs_shuff, ~] = get_DSI_vect(response_shuff, angles);
    end
    shuff_DSIs(:, shuff) = DSIs_shuff;
end

DSp = sum(shuff_DSIs > repmat(DSIs, 1, n_shuff), 2) / double(n_shuff);
DSp = DSp';

%% Raw concatenated activity (trials averaged) for heatmaps
concat_data = permute(data, [1 2 4 3]);
concat_data = reshape(concat_data, [Nneuron Ntrials Ndirection * size(data, 4)]);
cell_activity = squeeze(mean(concat_data, 2));

dsi = struct();
dsi.DSIs = DSIs;
dsi.PDs = PDs;
dsi.DSp = DSp;
dsi.response = response;
dsi.cell_activity = cell_activity;
dsi.angles = angles;
dsi.vecTheta = vecTheta;
dsi.vecSum = vecSum;
dsi.avg_dff_raw = mean(response, 2, 'omitnan');

end

function angles = direction_angles(n_dir)
    switch n_dir
        case 4
            angles = deg2rad([0 90 180 270]);
        case 8
            angles = deg2rad(0:45:315);
        case 12
            angles = deg2rad(0:30:330);
        otherwise
            angles = deg2rad(linspace(0, 360, n_dir + 1));
            angles = angles(1:end-1);
    end
end
