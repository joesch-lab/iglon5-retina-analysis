%% Permutation control for the data, check if the distribution are actually significant
% permutation control on whole distribution.

%
clear;
threshold_dsi = 0.3; 
threshold_dsp = 0.05;

path_mut = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/dsi/grouped_data/all_dsi_IGLON5_hom.mat';
path_wt = '<DATA_ROOT>/thy1jrgeco8.5/dsi/grouped_data/all_dsi_Thy1JRGECO8_5.mat';

dsi_mut = load(path_mut).data;
dsi_wt = load(path_wt).data;

[val_dsi_mut, val_dsp_mut, idx_FOV_mut] = get_DSIs(dsi_mut); 
[val_dsi_wt, val_dsp_wt, idx_FOV_wt] = get_DSIs(dsi_wt); 

% remove noise
val_dsi_mut_plt = val_dsi_mut(find(val_dsp_mut < threshold_dsp),1);
val_dsi_wt_plt = val_dsi_wt(find(val_dsp_wt < threshold_dsp),1);
idx_FOV_plt_wt = idx_FOV_wt(find(val_dsp_wt < threshold_dsp),1);
idx_FOV_plt_mut = idx_FOV_mut(find(val_dsp_mut < threshold_dsp),1);

plot_histogram_comparison(val_dsi_wt_plt, val_dsi_mut_plt, [], 'DSI', 0.05)
plot_histogram_comparison(val_dsi_wt, val_dsi_mut, [], 'DSI', 0.05)



%% permutation test - pooling all cells together and doing permutation

%  original mean difference
% diff_mean = mean(val_dsi_wt_plt) - mean(val_dsi_mut_plt);
diff_mean = mean(val_dsi_wt_plt) - mean(val_dsi_mut_plt);
all_dsi_plt = [val_dsi_wt_plt; val_dsi_mut_plt];

n_wt = numel(val_dsi_wt_plt);
n_hom = numel(val_dsi_mut_plt);
n_Perm = 10000;



perm_diffs = zeros(1, n_Perm);

%permutation test
for i = 1:n_Perm
    shuffled = all_dsi_plt(randperm(length(all_dsi_plt)));
    perm_WT = shuffled(1:n_wt);
    perm_Mut = shuffled(n_wt+1:end);
%     perm_diffs(i) = mean(perm_WT) - mean(perm_Mut);
    perm_diffs(i) = mean(perm_WT) - mean(perm_Mut);
end

% Two-sided p-value
p_val = mean(abs(perm_diffs) >= abs(diff_mean));

fprintf('Observed difference: %.3f\n', diff_mean);
fprintf('Permutation p-value: %.4f\n', p_val);

% Optional: visualize
figure;
histogram(perm_diffs, 50);
hold on;
xline(diff_mean, 'r', 'LineWidth', 2);
xlabel('Mean difference (WT - Mutant)');
ylabel('Freq.');




%% Test 2: permutation of FOV.


WT_fovVals   = splitapply(@mean, val_dsi_wt_plt, idx_FOV_plt_wt);   % mean per FOV
Mut_fovVals  = splitapply(@mean, val_dsi_mut_plt, idx_FOV_plt_mut); % mean per FOV

n_Fov_wt  = numel(WT_fovVals);
n_Fov_mut = numel(Mut_fovVals);
tot_Fov   = n_Fov_wt + n_Fov_mut;

% Observed difference in means
obs_diff = mean(WT_fovVals) - mean(Mut_fovVals);

% Pool all FOV means
all_fovVals = [WT_fovVals(:); Mut_fovVals(:)];

% Number of permutations
n_Perm = 10000;
perm_diffs = zeros(1,n_Perm);

for i = 1:n_Perm
    % Shuffle FOV labels
    rp = randperm(tot_Fov, tot_Fov);

    % Assign to groups with same sizes
    perm_WT  = all_fovVals(rp(1:n_Fov_wt));
    perm_Mut = all_fovVals(rp(n_Fov_wt+1:end));

    % Compute difference
    perm_diffs(i) = mean(perm_WT) - mean(perm_Mut);
end

% Two-sided p-value
p_val = mean(abs(perm_diffs) >= abs(obs_diff));

fprintf('Observed diff (FOV-level): %.3f\n', obs_diff);
fprintf('Permutation p-value: %.4f\n', p_val);

% Optional: visualize null distribution
figure;
histogram(perm_diffs, 50);
hold on;
xline(obs_diff, 'r', 'LineWidth', 2);
title('Permutation Test at FOV Level');
xlabel('Mean difference (WT - Mutant, per FOV)');
ylabel('Frequency');



%% shuffling lable while keeping locations

clear;
load('<DATA_ROOT>/aligned_dataset/aligned_wt.mat')
load("<DATA_ROOT>/aligned_dataset/aligned_hom.mat")

% --- Combine data ---
x_all   = [data_wt.x; data_hom.x];
y_all   = [data_wt.y; data_hom.y];
DSI_all = [data_wt.DSI_val; data_hom.DSI_val];
labels  = [ones(size(data_wt.DSI_val)); zeros(size(data_hom.DSI_val))]; % 1 = WT, 0 = mutant

n_perm = 10000;  % number of permutations
n_bins_x = 3;
n_bins_y = 3;

% --- Bin spatial coordinates ---
x_bins = discretize(x_all, n_bins_x);
y_bins = discretize(y_all, n_bins_y);

% --- Observed statistic ---
stat_real = mean(data_wt.DSI_val) - mean(data_hom.DSI_val);

% --- Initialize permutation array ---
perm_stats = zeros(n_perm,1);

% --- Permutation loop ---
for i = 1:n_perm
    shuffled_labels = zeros(size(labels));
    
    for xb = 1:n_bins_x
        for yb = 1:n_bins_y
            idx = find(x_bins==xb & y_bins==yb);
            if length(idx) > 1
                 shuffled_labels(idx) = labels(idx(randperm(length(idx))));
            elseif sum(idx) == 1
                shuffled_labels(idx) = labels(idx); % only one cell, no shuffle
            end
        end
    end
    
    % Compute statistic for this permutation
    perm_stats(i) = mean(DSI_all(shuffled_labels==1)) - mean(DSI_all(shuffled_labels==0));
end

% --- Compute p-value ---
p_val = mean(abs(perm_stats) >= abs(stat_real));

% --- Display results ---
fprintf('Observed DSI difference: %.3f\n', stat_real);
fprintf('Permutation p-value (by location): %.4f\n', p_val);

figure; 
histogram(perm_stats, 50, 'FaceColor', [0.7 0.7 0.9]); % null distribution
hold on;

% Add a vertical line for the observed DSI difference
yl = ylim; % get current y-axis limits
plot([stat_real stat_real], yl, 'r-', 'LineWidth', 2);


% Labels and title
xlabel('DSI Difference (WT - Mutant)');
ylabel('Frequency');
title(sprintf('Permutation Test (p = %.4f)', p_val));
legend('Null distribution', 'Observed difference', 'Location', 'Best');

hold off;

for xb = 1:n_bins_x
    for yb = 1:n_bins_y
        idx = find(x_bins==xb & y_bins==yb);
        fprintf('Bin (%d,%d): WT=%d, Mutant=%d\n', xb, yb, sum(labels(idx)==1), sum(labels(idx)==0));
    end
end

%% Shuffling lable while preserving locations with downsampling to match number

% downsampling of the dataset based on bins
wt_sub = [];
hom_sub = [];
for xb = 1:n_bins_x
    for yb = 1:n_bins_y
        idx = find(x_bins==xb & y_bins==yb);
        if isempty(idx), continue; end

        wt_idx  = idx(labels(idx)==1);
        hom_idx = idx(labels(idx)==0);

        n_wt  = numel(wt_idx);
        n_hom = numel(hom_idx);

        if n_wt > 0 && n_hom > 0
            n_min = min(n_wt, n_hom);
            wt_sub  = [wt_sub; datasample(DSI_all(wt_idx),  n_min, 'Replace', false)];
            hom_sub = [hom_sub; datasample(DSI_all(hom_idx), n_min, 'Replace', false)];
          
        end
    end
end
stat_real = mean(wt_sub)-mean(hom_sub);

% --- Initialize permutation array ---
perm_stats = zeros(n_perm,1);

% --- Permutation loop ---
for i = 1:n_perm
    perm_wt = [];
    perm_mut = [];
    for xb = 1:n_bins_x
        for yb = 1:n_bins_y
            idx = find(x_bins==xb & y_bins==yb);
            if isempty(idx), continue; end

            wt_idx  = idx(labels(idx)==1);
            hom_idx = idx(labels(idx)==0);

            n_wt  = numel(wt_idx);
            n_hom = numel(hom_idx);

            if n_wt > 0 && n_hom > 0
                n_min = min(n_wt, n_hom);

                % pool both groups together
                pooled = [DSI_all(wt_idx); DSI_all(hom_idx)];

                % shuffle pooled
                shuffled = pooled(randperm(length(pooled)));

                % assign new WT/Mut (downsampled equally)
                perm_wt  = [perm_wt; shuffled(1:n_min)];
                perm_mut = [perm_mut; shuffled(n_min+1:2*n_min)];

            end
        end
    end
    perm_stats(i) = mean(perm_wt)- mean(perm_mut);
end

% --- Compute p-value ---
p_val = mean(abs(perm_stats) >= abs(stat_real));

% --- Display results ---
fprintf('Observed downsampled DSI difference: %.3f\n', stat_real);
fprintf('Permutation p-value (by location + downsampling): %.4f\n', p_val);

figure; 
histogram(perm_stats, 50, 'FaceColor', [0.7 0.7 0.9]); % null distribution
hold on;
yl = ylim;
plot([stat_real stat_real], yl, 'r-', 'LineWidth', 2);
xlabel('DSI Difference (WT - Mutant)');
ylabel('Frequency');
title(sprintf('Permutation Test with Downsampling (p = %.4f)', p_val));
legend('Null distribution', 'Observed difference', 'Location', 'Best');
hold off;






%% Permutation whithin the directions - mapping of the clusters

cardinal_angles = deg2rad([0, 90, 180, 270]);  % Nasal, Dorsal, Temporal, Ventral
cardinal_labels = ["Nasal", "Dorsal", "Temporal", "Ventral"];
hexColors = ["#0006FF", "#BB6700", "#82009D", "#B5B13C"]; % consistent colors

% Convert hex colors to RGB
colors = zeros(length(hexColors), 3); 
for i = 1:length(hexColors)
    colors(i, :) = sscanf(hexColors(i).char, '#%2x%2x%2x', 3)'/255;
end

% Function to assign theta to closest cardinal direction
assign_cardinal = @(theta) ...
    arrayfun(@(th) find(abs(angle(exp(1i*(th - cardinal_angles)))) == min(abs(angle(exp(1i*(th - cardinal_angles))))), 1), theta);

% ===== WT =====
theta_wt = atan2(data_wt.v,  data_wt.u); % Angle in radians
r_wt = data_wt.DSI_val;

% Assign each cell to nearest cardinal direction
clusteridx_remap = assign_cardinal(theta_wt);

% Plot
figure;
pax = polaraxes;
hold on
pax.ThetaTickLabel = {};
rlim([0 1]);

for ii = 1:4
    idx_clust = find(clusteridx_remap == ii);
    alpha_vals = linspace(0.3, 1, length(idx_clust));  
    for jj = 1:length(idx_clust)
        this_alpha = alpha_vals(jj);
        this_color = [colors(ii,:), this_alpha];
        polarplot([0, theta_wt(idx_clust(jj))], [0, r_wt(idx_clust(jj))], 'Color', this_color, 'LineWidth', 1);
    end
end

%===== HOM =====
theta_hom = atan2(data_hom.v,  data_hom.u); % Angle in radians
r_hom = data_hom.DSI_val;

% Assign each cell to nearest cardinal direction
clusteridx_remap_h = assign_cardinal(theta_hom);

% Plot
figure;
pax = polaraxes;
hold on
pax.ThetaTickLabel = {};
rlim([0 1]);

for ii = 1:4
    idx_clust = find(clusteridx_remap_h == ii);
    alpha_vals = linspace(0.3, 1, length(idx_clust));  
    for jj = 1:length(idx_clust)
        this_alpha = alpha_vals(jj);
        this_color = [colors(ii,:), this_alpha];
        polarplot([0, theta_hom(idx_clust(jj))], [0, r_hom(idx_clust(jj))], 'Color', this_color, 'LineWidth', 1);
    end
end

%% 
clusteridx_remap_all = [clusteridx_remap; clusteridx_remap_h];

diff_mean = nan(1,4,1000);

for ii =  1:1000
    for jj = 1:4
        
        wt_vals = data_wt.DSI_val(clusteridx_remap == jj);
        hom_vals = data_hom.DSI_val(clusteridx_remap_h == jj);
        
        % cluster with less cells
        n_min = min(numel(wt_vals), numel(hom_vals));
        if n_min > 0
            
            wt_sub = datasample(wt_vals,  n_min, 'Replace', false);
            hom_sub = datasample(hom_vals, n_min, 'Replace', false);
            diff_mean(1,jj,ii) = mean(wt_sub) - mean(hom_sub);
    
        end
    end
end
diff_mean = mean(diff_mean,3);

% do permutation
diff_perm = nan(n_perm, 4);

for ii = 1:n_perm
    for jj = 1:4
        % Get all cells from cluster j
        vals_wt  = data_wt.DSI_val(clusteridx_remap   == jj);
        vals_hom = data_hom.DSI_val(clusteridx_remap_h == jj);
        vals_all = [vals_wt; vals_hom];

        n_wt  = numel(vals_wt);
        n_hom = numel(vals_hom);
        n_min = min(n_wt, n_hom);

        if n_min > 0
            % Shuffle labels only within this cluster
            perm_idx = randperm(numel(vals_all));
            new_wt  = vals_all(perm_idx(1:n_wt));
            new_hom = vals_all(perm_idx(n_wt+1:end));

            % Downsample to equal group sizes
            wt_sub  = datasample(new_wt,  n_min, 'Replace', false);
            hom_sub = datasample(new_hom, n_min, 'Replace', false);

            diff_perm(ii, jj) = mean(wt_sub) - mean(hom_sub);
        end
    end
end

% --- Compute p-values per cluster ---
pvals = mean(abs(diff_perm) >= abs(diff_mean), 1, 'omitnan');

% --- Plot results ---
figure;
for jj = 1:4
    subplot(2,2,jj);
    histogram(diff_perm(:,jj), 40, 'FaceColor',[0.5 0.5 0.5], 'EdgeColor','none'); 
    hold on;
    yl = ylim;
    plot([diff_mean(jj) diff_mean(jj)], yl, 'r-', 'LineWidth',2);
    hold off;

    title(sprintf('Cluster %d (p=%.3f)', jj, pvals(jj)));
    xlabel('Difference in mean DSI');
    ylabel('Count');
end
sgtitle('Permutation test (labels shuffled within clusters)');

%% Auxiliary functions


function [out_DSIs, out_DSp, idx_FOV] = get_DSIs(in_data) 
    out_DSIs = [];
    out_DSp = [];
    idx_FOV = [];
    for jj = 1 : size(in_data, 1)
        out_DSIs = [out_DSIs; in_data(jj).DSIs];
        out_DSp = [out_DSp; in_data(jj).DSp];
        dd = ones(size(in_data(jj).DSIs,1),1)*jj;
        idx_FOV = [idx_FOV; dd];
    end
end
