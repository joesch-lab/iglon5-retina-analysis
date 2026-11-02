% this will be a function to get temporal spatial RF in the same plot as in
% "Molecular identification of a retinal cell type that responds to upward
% motion " Nature 2008\


% inputs
clear;

%% loop through all recordings
% in_path = '<DATA_ROOT>/thy1jrgeco8.5/rf/';
% delta_map =load('<DATA_ROOT>/thy1jrgeco8.5/rf/delta_shift_wt.mat').delta_wt_map;

delta_map = load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf/delta_shift_hom.mat').delta_hom_map;
in_path = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf';



files = dir(in_path);

% loading
j=0;
spatio_temp_all = {};
for ff = 1:size(files,1)
    file = files(ff);
    if contains(file.name, 'rfs_')
        pathrf = fullfile(in_path,file.name);  
        load(pathrf)
        j = j + 1;

        % Extract timestamp using regular expressions
        tokens = regexp(pathrf, 'rfs_of_(\d{8}-\d{6})', 'tokens');
        disp(tokens)
        
        if ~isempty(tokens)
            timestamp = tokens{1}{1}; % Extracted timestamp
        
            % Construct file path
            dsi_name = sprintf('dsi/dsi_%s.mat', timestamp);

           
            dsi_path = fullfile(in_path, dsi_name);%sprintf('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf/dsi/dsi_%s.mat', timestamp);
            load(dsi_path);
            disp('Data loaded')
            disp(pathrf)
        end

        idx_DS = find(dsi.DSIs > 0.3 & dsi.DSp < 0.05);
        
        % gaussian fit - get peak2noise
        peak2noiselog = {rf.gaussianProps.peak2noise_log};
        peak2noiselog(cellfun(@isempty, peak2noiselog)) = {0}; % Replace empty cells with zero
        peak2noiselog = cell2mat(peak2noiselog);
        
        % get id x> SNR and DS
        peak2noiselog_ds = peak2noiselog(1,idx_DS);
        idx_SNR_ds = find(peak2noiselog_ds>15);
        idx_final = idx_DS(idx_SNR_ds);  % use this to index origigoogelnal dataset (is DS and SNR)
        
        % get u, v 
        theta = dsi.vecTheta(idx_final);
        [u, v] = pol2cart(theta, ones(size(theta,1),1));
        
        
        norm_filter = normalize_filter(rf.filter, rf.filter_opt);
        norm_filter_ds = norm_filter(idx_final,:,:,:); % neuron*x*y*time
        
        %check  spatial point with maximum variance, get center and invert if
        %needed
        invert_center = zeros(size(norm_filter_ds,1),1);
        t_max = zeros(size(norm_filter_ds,1),1);
        for neu = 1:size(norm_filter_ds,1)
            filt = squeeze(norm_filter_ds(neu,:,:,:));
            idx = idx_final(neu);
            t = rf.splitrf{1,idx}.t; %get it form split RF
            t_max(neu,1) = t;
            centerloc_avg = mean(filt(48:52,48:52,t),[1,2]);
            % flag if need to invert center or not
            if centerloc_avg > 0
                invert_center(neu,1) = 1;
            else
                invert_center(neu,1) = 0;
            end
        end
        
        
        spatio_temp = zeros(size(norm_filter_ds,4),size(norm_filter_ds,2),size(norm_filter_ds,1)); % time*x*neuron
        for i = 1:size(norm_filter_ds,4)
            
            norm_filt_i = squeeze(norm_filter(idx_final,:,:,i)); % neuron*x*y
            norm_filt_i = permute(norm_filt_i, [2, 3, 1]);       % re - order dimensions to [X Y cells]
        
            aligned_matrices = align_and_average_matrices(u, v, norm_filt_i,0,invert_center);
            % get avg of x
            avg_x = squeeze(mean(aligned_matrices(20:80,:,:), 1)); %average just a small portion close to the center, x*neuron 20:80
            spatio_temp(i,:,:) = avg_x;
        
        end 
        spatio_temp_all{j,1} = spatio_temp;
    end 
    
end


%% Shift according to map - fix timing issue

aligned_all = cell(size(spatio_temp_all));

for j = 1:numel(spatio_temp_all)
    S = spatio_temp_all{j};              % nT x nX x nNeu
    if isempty(S), aligned_all{j} = []; continue; end

    shift = delta_map;   
    
    [nT, nX, nNeu] = size(S);
    A = nan(size(S));

    for c = 1:nNeu
        rf_c = S(:, :, c);   % time x space

        if shift > 0
            A(1+shift:end, :, c) = rf_c(1:end-shift, :);
            A(1:shift, :, c) = NaN;
        elseif shift < 0
            A(1:end+shift, :, c) = rf_c(1-shift:end, :);
            A(end+shift+1:end, :, c) = NaN;
        else
            A(:, :, c) = rf_c;
        end
    end

    aligned_all{j} = A;
end



%% Example plot
spatiotemp_matrix = [];
for i = 1:numel(aligned_all)
    spatiotemp_matrix = cat(3,spatiotemp_matrix,aligned_all{i});
end

% population-average spatio-temporal RF without temporal alignment
avg_spatiotemp_noalign = mean(spatiotemp_matrix, 3);

% --- build temporally aligned version -------------------------------------
% estimate peak time for each neuron from the spatial center
nT = size(spatiotemp_matrix, 1);
nX = size(spatiotemp_matrix, 2);
nCells = size(spatiotemp_matrix, 3);

center_x = round(nX/2);
t_peak = zeros(nCells, 1);

for c = 1:nCells
    rf_c = squeeze(spatiotemp_matrix(:, :, c));      % time * x
    center_trace = rf_c(:, center_x);               % temporal trace at spatial center
    [~, t_idx] = max(abs(center_trace));            % peak time (ON or OFF)
    t_peak(c) = t_idx;
end

% choose a reference time (median peak) to align to
t_ref = round(median(t_peak));

aligned_spatiotemp = nan(size(spatiotemp_matrix));  % time * x * cells
for c = 1:nCells
    rf_c = squeeze(spatiotemp_matrix(:, :, c));
    shift = t_ref - t_peak(c);

    if shift > 0
        % shift forward in time, pad start with NaNs
        aligned_spatiotemp(1+shift:end, :, c) = rf_c(1:end-shift, :);
        aligned_spatiotemp(1:shift, :, c) = NaN;
    elseif shift < 0
        % shift backward in time, pad end with NaNs
        aligned_spatiotemp(1:end+shift, :, c) = rf_c(1-shift:end, :);
        aligned_spatiotemp(end+shift+1:end, :, c) = NaN;
    else
        % no shift
        aligned_spatiotemp(:, :, c) = rf_c;
    end
end

avg_spatiotemp_align = mean(aligned_spatiotemp, 3, 'omitnan');

% --- plotting: non-aligned vs temporally aligned -------------------------
figure;

lat_s = rf.filter_opt.latencies(:);          % seconds
assert(numel(lat_s) >= nT, 'latencies length must match nT');
lat_s = lat_s(1:nT);

t_min_s = -0.7;   % same as -700 ms
t_max_s =  0.7;
idx_t = find(lat_s >= t_min_s & lat_s <= t_max_s);
lat_crop_s = lat_s(idx_t);
lat_crop_ms = lat_crop_s * 1000;

avg_noalign_crop = avg_spatiotemp_noalign(idx_t, :);
avg_align_crop   = avg_spatiotemp_align(idx_t, :);

x = 1:nX;   % or µm: ((1:nX)-(nX+1)/2) * rf.filter_opt.px_size

subplot(1,2,1);
imagesc(x, lat_crop_ms, avg_noalign_crop, [-0.1 0.1]);
axis xy; colormap(flipud(othercolor("RdBu11")));
xlabel('Position (column)'); ylabel('Time (ms)');
title('Population RF (no FOV temporal shift)');

subplot(1,2,2);
imagesc(x, lat_crop_ms, avg_align_crop, [-0.1 0.1]);
axis xy; colormap(flipud(othercolor("RdBu11")));
xlabel('Position (column)'); ylabel('Time (ms)');
title('Population RF (FOV-aligned)');


%%
% single neuron
figure;
imagesc(spatio_temp(:,:,15), [-0.2 0.2])
colormap(flipud(othercolor("RdBu11")));
