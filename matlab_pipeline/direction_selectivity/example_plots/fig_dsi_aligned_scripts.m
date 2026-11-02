%% figure of DSI directions aligned in respect to the optic nerve
% panels c and f: position of recorded cells in space coordinates
clear;
load('<DATA_ROOT>/aligned_dataset/aligned_wt2.mat')
load("<DATA_ROOT>/aligned_dataset/aligned_hom2.mat")

% 

% from alignment
scaling_factor = 1.4243;
original_pixel_per_um = 1.1;
pix_per_um = original_pixel_per_um/scaling_factor;


% wt - all cells
figure('Position', [100, 100, 800, 600]);
scatter(data_wt.x_all, data_wt.y_all, "filled", 'MarkerFaceColor', "#606060")
hold on
scatter(data_wt.x, data_wt.y, "filled", 'MarkerFaceColor', "#7F0009")
xline(0,'k','LineWidth',3)
yline(0,'k','LineWidth',3)

% Add a custom scale bar (e.g., 50 pixels long)
x_start = min(data_wt.x_all) + 1295;   % Start of scale bar
y_pos = max(data_wt.y_all) - 20;     % Vertical position
bar_length = 1000;                     % Length in pixels

% Draw the line (scale bar)
plot([x_start, x_start + bar_length], [y_pos, y_pos], 'k', 'LineWidth', 2);

% Label the scale bar
text(x_start + bar_length / 2, y_pos - 100, '1  mm', ...
    'HorizontalAlignment', 'center', 'FontSize', 10);

legend('all cells', 'DS cels', 'optic nerve')
set(gca,'Ydir','reverse')
axis off


% hom - all cells
figure('Position', [100, 100, 800, 600]);
scatter(data_hom.x_all, data_hom.y_all, "filled", 'MarkerFaceColor', "#606060")
hold on
scatter(data_hom.x, data_hom.y, "filled", 'MarkerFaceColor', "#7F0009")
xline(0,'k','LineWidth',3)
yline(0,'k','LineWidth',3)


% Add a custom scale bar (e.g., 50 pixels long)
x_start = min(data_wt.x_all) + 1295;   % Start of scale bar
y_pos = max(data_wt.y_all) - 20;     % Vertical position
bar_length = 1000;                     % Length in pixels

% Draw the line (scale bar)
plot([x_start, x_start + bar_length], [y_pos, y_pos], 'k', 'LineWidth', 2);

% Label the scale bar
text(x_start + bar_length / 2, y_pos - 100, '1  mm', ...
    'HorizontalAlignment', 'center', 'FontSize', 10);

%legend('all cells', 'DS cels', 'optic nerve')
set(gca,'Ydir','reverse')
axis off


%% Percentage of recorded cells in quadrant in WT and KO

% count cells in 4 quadrant
n_quadrant = 4;
count_by_quadrant = zeros(1,n_quadrant); 
Q1_wt = [];
Q2_wt = [];
Q3_wt = [];
Q4_wt = [];

for ii = 1:size(data_wt.x,1)

    xi = data_wt.x(ii);
    yi = data_wt.y(ii);
    if xi < 0 && yi < 0
        count_by_quadrant(1,1) = count_by_quadrant(1,1) + 1;
        Q1_wt =[Q1_wt; data_wt.DSI_val(ii)];
    end
    if xi < 0 && yi > 0
        count_by_quadrant(1,2) = count_by_quadrant(1,2) + 1;
        Q2_wt =[Q2_wt; data_wt.DSI_val(ii)];
    end
    if xi > 0 && yi > 0
        count_by_quadrant(1,3) = count_by_quadrant(1,3) + 1;
        Q3_wt =[Q3_wt; data_wt.DSI_val(ii)];
    end
    if xi > 0 && yi < 0
        count_by_quadrant(1,4) = count_by_quadrant(1,4) + 1;
        Q4_wt =[Q4_wt; data_wt.DSI_val(ii)];
    end
end

count_by_quadrant_ko = zeros(1,n_quadrant); 
Q1_hom = [];
Q2_hom = [];
Q3_hom = [];
Q4_hom = [];
for ii = 1:size(data_hom.x,1)

    xi = data_hom.x(ii);
    yi = data_hom.y(ii);
    if xi < 0 && yi < 0
        count_by_quadrant_ko(1,1) = count_by_quadrant_ko(1,1) + 1;
        Q1_hom =[Q1_hom; data_hom.DSI_val(ii)];
    end
    if xi < 0 && yi > 0
        count_by_quadrant_ko(1,2) = count_by_quadrant_ko(1,2) + 1;
        Q2_hom =[Q2_hom; data_hom.DSI_val(ii)];
    end
    if xi > 0 && yi > 0
        count_by_quadrant_ko(1,3) = count_by_quadrant_ko(1,3) + 1;
        Q3_hom =[Q3_hom; data_hom.DSI_val(ii)];
    end
    if xi > 0 && yi < 0
        count_by_quadrant_ko(1,4) = count_by_quadrant_ko(1,4) + 1;
        Q4_hom =[Q4_hom; data_hom.DSI_val(ii)];
    end
end

% Combine quadrants into dorsal / ventral halves (based on y sign)
% Dorsal: quadrants with yi > 0 (Q2, Q3)
% Ventral: quadrants with yi < 0 (Q1, Q4)

Dorsal_wt   = [Q2_wt; Q3_wt];
Ventral_wt  = [Q1_wt; Q4_wt];
Dorsal_hom  = [Q2_hom; Q3_hom];
Ventral_hom = [Q1_hom; Q4_hom];

% Violin plot of DSI on dorsal vs ventral axis (WT vs KO)

all_dsi = [
    Dorsal_wt;
    Dorsal_hom;
    Ventral_wt;
    Ventral_hom
];

group_labels = [
    repmat({'Dorsal WT'},  numel(Dorsal_wt),   1);
    repmat({'Dorsal KO'},  numel(Dorsal_hom),  1);
    repmat({'Ventral WT'}, numel(Ventral_wt),  1);
    repmat({'Ventral KO'}, numel(Ventral_hom), 1)
];

figure;
violinplot(all_dsi, group_labels);   % requires violinplot.m on path
ylabel('DSI');
title('DSI distribution: dorsal vs ventral (WT vs KO)');
box off;

% Statistics: WT vs KO in dorsal and ventral halves

p_ttest_dorsal    = NaN;
p_ttest_ventral   = NaN;
p_ranksum_dorsal  = NaN;
p_ranksum_ventral = NaN;

if numel(Dorsal_wt) > 1 && numel(Dorsal_hom) > 1
    [~, p_ttest_dorsal]  = ttest2(Dorsal_wt, Dorsal_hom);
    p_ranksum_dorsal     = ranksum(Dorsal_wt, Dorsal_hom);
end

if numel(Ventral_wt) > 1 && numel(Ventral_hom) > 1
    [~, p_ttest_ventral] = ttest2(Ventral_wt, Ventral_hom);
    p_ranksum_ventral    = ranksum(Ventral_wt, Ventral_hom);
end

disp('p-values (ttest2) WT vs KO: [dorsal, ventral]');
disp([p_ttest_dorsal, p_ttest_ventral]);

disp('p-values (ranksum) WT vs KO: [dorsal, ventral]');
disp([p_ranksum_dorsal, p_ranksum_ventral]);

%% Panels d and g: direction selective vectors

% wt
theta = atan2(data_wt.v,  data_wt.u); % Angle in radians
r = data_wt.DSI_val;

[silValue, clusteridx] = clusterDS(theta, 4, 'silhouette'); % K-means clustering

% change cluster to correspond to cardinal directions
% i want change lables such that cluster 1 is nasal, 2 dorsal, 3 temporal
% and 4 ventral
% Define cardinal directions (in radians)
cardinal_angles = deg2rad([0, 90, 180, 270]);  % Nasal, Dorsal, Temporal, Ventral
cardinal_labels = ["Nasal", "Dorsal", "Temporal", "Ventral"];

% Compute circular mean angle of each cluster
cluster_means = zeros(4,1);
for k = 1:4
    u_k_mean = mean(data_wt.u(clusteridx == k));
    v_k_mean = mean(data_wt.v(clusteridx == k));
    cluster_means(k) = mod(atan2(v_k_mean, u_k_mean), 2*pi);
    
end

% Match each cluster to closest cardinal direction
cluster_to_cardinal = zeros(4,1);
assigned = false(4,1);  % to track assigned cardinal directions

for k = 1:4
    dists =  abs(angle(exp(1i*(cluster_means(k) - cardinal_angles))));
    
    % Make sure each cardinal direction is used only once
    dists(assigned) = Inf;
    [~, idx] = min(dists);
    
    cluster_to_cardinal(k) = idx;
    assigned(idx) = true;
end

% Remap cluster indices
clusteridx_remap = zeros(size(clusteridx));
for k = 1:4
    clusteridx_remap(clusteridx == k) = cluster_to_cardinal(k);
end


% plot
%colors = lines(silValue.OptimalK);
hexColors = ["#EDB11F", "#82009D", "#D85426","#1772BA"];
colors = zeros(length(hexColors), 3);  % preallocate
for i = 1:length(hexColors)
    colors(i, :) = hex2rgb(char(hexColors(i)));
end
   
figure;
pax = polaraxes;
hold on
%pax.ThetaTick = [];      % remove angular tick marks
% pax.RTick = [];          % remove radial tick marks
pax.ThetaTickLabel = {}; % remove angular tick labels
% pax.RTickLabel = {};     % remove radial tick labels
% pax.GridAlpha = 0;       % remove grid lines
% pax.RColor = 'none';     % remove radial axis line
% pax.ThetaColor = 'none'; % remove angular axis line

for ii = 1: silValue.OptimalK
    idx_clust = find(clusteridx_remap==ii);
    alpha_vals = linspace(0.3, 1, size(idx_clust,1));  % adjust range as needed
    for jj = 1:size(idx_clust,1)
    this_alpha = alpha_vals(jj);  % get current alpha value
    this_color = [colors(ii,:), this_alpha];  %     
    polarplot([0, theta(idx_clust(jj))],[0 r(idx_clust(jj))], 'Color', this_color, 'LineWidth',1);
    hold on
    end
end

% theta_circ = linspace(0, 2*pi, 500);
% r_circ = ones(size(theta_circ));  % radius = 1 (outer)
% polarplot(theta_circ, r_circ, 'k-', 'LineWidth', 1.5);  % black circle

hold off  
rlim([0 1])



%%
% hom
theta_h = atan2(data_hom.v,  data_hom.u); % Angle in radians
r_h = data_hom.DSI_val;

[silValue, clusteridx_h] = clusterDS(theta_h, 4, 'silhouette'); % K-means clustering

% change cluster to correspond to cardinal directions
% i want change lables such that cluster 1 is nasal, 2 dorsal, 3 temporal
% and 4 ventral
% Define cardinal directions (in radians)
cardinal_angles = deg2rad([0, 90, 180, 270]);  % Nasal, Dorsal, Temporal, Ventral
cardinal_labels = ["Nasal", "Dorsal", "Temporal", "Ventral"];

% Compute circular mean angle of each cluster
cluster_means = zeros(4,1);
for k = 1:4
    u_k_mean = mean(data_hom.u(clusteridx_h == k));
    v_k_mean = mean(data_hom.v(clusteridx_h == k));
    cluster_means(k) = mod(atan2(v_k_mean, u_k_mean), 2*pi);
    
end

% Match each cluster to closest cardinal direction
cluster_to_cardinal = zeros(4,1);
assigned = false(4,1);  % to track assigned cardinal directions

for k = 1:4
    dists =  abs(angle(exp(1i*(cluster_means(k) - cardinal_angles))));
    
    % Make sure each cardinal direction is used only once
    dists(assigned) = Inf;
    [~, idx] = min(dists);
    
    cluster_to_cardinal(k) = idx;
    assigned(idx) = true;
end

% Remap cluster indices
clusteridx_remap_h = zeros(size(clusteridx_h));
for k = 1:4
    clusteridx_remap_h(clusteridx_h == k) = cluster_to_cardinal(k);
end

     
figure;
pax = polaraxes;
hold on
pax.ThetaTick = [];
%pax.RTick = [];
pax.ThetaTickLabel = {};
% pax.RTickLabel = {};
% pax.GridAlpha = 0;
% pax.RColor = 'none';
% pax.ThetaColor = 'none';

for ii = 1: silValue.OptimalK
    idx_clust = find(clusteridx_remap_h==ii);
    alpha_vals = linspace(0.3, 1, size(idx_clust,1));  % adjust range as needed
    for jj = 1:size(idx_clust,1)
    this_alpha = alpha_vals(jj);  % get current alpha value
    this_color = [colors(ii,:), this_alpha];  %     
    polarplot([0, theta_h(idx_clust(jj))],[0 r_h(idx_clust(jj))], 'Color', this_color, 'LineWidth',1);
    hold on
    end
end
% theta_circ = linspace(0, 2*pi, 500);
% r_circ = ones(size(theta_circ));  % radius = 1 (outer)
% polarplot(theta_circ, r_circ, 'k-', 'LineWidth', 1.5);  % black circle

hold off  
rlim([0 1])

% %% Panel B:
% % activity per cluster
% 
% for ii = 1:silValue.OptimalK
%     idx_clust = find(clusteridx_remap==ii);
%     data_temp = data_wt.cell_activity(idx_clust,:);
%     figure;
%     imagesc(data_temp)
%     colormap('redblue')
% end
% 


%% Histogram of direction selectivity, panel e and h

% wt
% figure;
% polarhistogram(theta,30);

theta_deg = rad2deg(mod(theta, 2*pi));  % ensure values are 0–360°
edges = 0:(360/24):360;  

[counts, edges] = histcounts(theta_deg, edges);
centers = edges(1:end-1) + diff(edges)/2;

figure('Position',[600 100 500 900]);
barh(centers, counts, 'FaceColor', [0.3 0.5 0.8]);
ylim([0 360]);
yticks([0 90 180 270 360]);
yticklabels({'N', 'D', 'T', 'V', 'N'});
xlabel('Count');
ylabel('Direction');
title('Directional Histogram');
 % Customize axes
        ax = gca;
        ax.FontSize = 20;
        ax.Box = 'off';
        ax.LineWidth = 2;


% hom

theta_deg = rad2deg(mod(theta_h, 2*pi));  % ensure values are 0–360°
edges = 0:(360/24):360;  

[counts, edges] = histcounts(theta_deg, edges);
centers = edges(1:end-1) + diff(edges)/2;

figure('Position',[600 100 500 900]);
barh(centers, counts, 'FaceColor', [0.3 0.5 0.8]);
ylim([0 360]);
yticks([0 90 180 270 360]);
yticklabels({'N', 'D', 'T', 'V', 'N'});
xlabel('Count');
ylabel('Direction');
title('Directional Histogram');
 % Customize axes
        ax = gca;
        ax.FontSize = 20;
        ax.Box = 'off';
        ax.LineWidth = 2;



%% figure I: DSI divided by clusters

% wt and hom
% Input: from your workspace
cluster_idx_hom = clusteridx_remap_h';
dsi_hom = data_hom.DSI_val';

cluster_idx_wt = clusteridx_remap';
dsi_wt = data_wt.DSI_val';

% Find all unique clusters and sort
clusters = unique([cluster_idx_hom, cluster_idx_wt]);
num_clusters = length(clusters);

% Preallocate cell arrays to hold per-cluster data
hom_per_cluster = cell(1, num_clusters);
wt_per_cluster  = cell(1, num_clusters);

% Group DSI values by cluster
for i = 1:num_clusters
    c = clusters(i);
    hom_per_cluster{i} = dsi_hom(cluster_idx_hom == c);
    wt_per_cluster{i}  = dsi_wt(cluster_idx_wt == c);
end

% Pad to same length with NaNs to form matrices
max_len = max(cellfun(@(x) length(x), [hom_per_cluster, wt_per_cluster]));

% Convert to matrices with NaN padding
dsi_hom_mat = NaN(max_len, num_clusters);
dsi_wt_mat  = NaN(max_len, num_clusters);

for i = 1:num_clusters
    dsi_hom_mat(1:length(hom_per_cluster{i}), i) = hom_per_cluster{i};
    dsi_wt_mat(1:length(wt_per_cluster{i}), i)   = wt_per_cluster{i};
end

% ==== Plotting ====

figure;
hold on;

% Violin plot for WT (black)
vp_wt = violinplot(dsi_wt_mat, 1:num_clusters, ...
   'ViolinAlpha', 0.5, 'ShowData', true, 'Width', 0.18);

% Violin plot for HOM (red)
vp_hom = violinplot(dsi_hom_mat, 1:num_clusters, ...
    'ViolinAlpha', 0.5, 'ShowData', true, 'Width', 0.18);

% Offset the violin plots
for i = 1:num_clusters
    
     thisColor = colors(i, :);

    % HOM to the right
    vp_hom(i).ViolinPlot.XData     = vp_hom(i).ViolinPlot.XData + 0.2;
    vp_hom(i).BoxPlot.XData        = vp_hom(i).BoxPlot.XData + 0.2;
    vp_hom(i).ScatterPlot.XData    = vp_hom(i).ScatterPlot.XData + 0.2;
    vp_hom(i).MedianPlot.XData     = vp_hom(i).MedianPlot.XData + 0.2;
    vp_hom(i).ScatterPlot.Marker = 'diamond';
    vp_hom(i).ViolinPlot.FaceColor = thisColor;
    vp_hom(i).ScatterPlot.MarkerFaceColor = thisColor;  % DOT COLOR
    vp_hom(i).ScatterPlot.MarkerEdgeColor = thisColor;
  

    % WT to the left
    vp_wt(i).ViolinPlot.XData      = vp_wt(i).ViolinPlot.XData - 0.2;
    vp_wt(i).BoxPlot.XData         = vp_wt(i).BoxPlot.XData - 0.2;
    vp_wt(i).ScatterPlot.XData     = vp_wt(i).ScatterPlot.XData - 0.2;
    vp_wt(i).MedianPlot.XData      = vp_wt(i).MedianPlot.XData - 0.2;
    vp_wt(i).ViolinPlot.FaceColor = thisColor;
    vp_wt(i).ScatterPlot.MarkerFaceColor = thisColor;  % DOT COLOR
    vp_wt(i).ScatterPlot.MarkerEdgeColor = thisColor;

   
end

% Formatting
xticks(1:num_clusters);
xticklabels(cardinal_labels);

xlabel('Cluster');
ylabel('DSI');
title('WT vs HOM by Cluster');

box on;
ylim([0,1])


hold off;

% statistics on violin plots

% Initialize p-value array
p_values = NaN(1, num_clusters);

% Perform KS test (non-parametric) per cluster
for i = 1:num_clusters
    group1 = wt_per_cluster{i};   % WT
    group2 = hom_per_cluster{i};  % HOM

    % Only test if both groups have at least 2 values
    if numel(group1) >= 2 && numel(group2) >= 2
       [~, p_values(i)] = kstest2(group1, group2);
    end
end
% Bonferroni Correction
% Number of clusters/tests
m = num_clusters;

% Bonferroni correction
p_corr = p_values * m;
p_corr(p_corr > 1) = 1;  % cap at 1



% Add significance stars
for i = 1:num_clusters
    if ~isnan(p_values(i))
        y_max = max([dsi_hom_mat(:,i); dsi_wt_mat(:,i)], [], 'omitnan'); % top of violin
        y_pos = y_max + 0.05;  % spacing above violins

        % Format p-value as stars
        if p_corr(i) < 0.001
            stars = '***';
        elseif p_corr(i) < 0.01
            stars = '**';
        elseif p_corr(i) < 0.05
            stars = '*';
        else
            stars = 'n.s.';  % not significant
        end

        text(i, y_pos, stars, 'HorizontalAlignment', 'center', ...
             'FontSize', 12, 'FontWeight', 'bold');
    end
end


%% ON and ON OFF dsi
% Violin plot of DSI for ON and ON-OFF DS cells, WT vs KO

% Extract DSI values for ON and ON-OFF DS cells (WT)
if isfield(data_wt, 'on_idx') && isfield(data_wt, 'on_off_idx')
    dsi_on_wt    = data_wt.DSI_val(data_wt.on_idx);
    dsi_onoff_wt = data_wt.DSI_val(data_wt.on_off_idx);
else
    dsi_on_wt    = [];
    dsi_onoff_wt = [];
end

% Extract DSI values for ON and ON-OFF DS cells (KO / hom)
if isfield(data_hom, 'on_idx') && isfield(data_hom, 'on_off_idx')
    dsi_on_hom    = data_hom.DSI_val(data_hom.on_idx);
    dsi_onoff_hom = data_hom.DSI_val(data_hom.on_off_idx);
else
    dsi_on_hom    = [];
    dsi_onoff_hom = [];
end

% Concatenate data and group labels for violinplot
all_dsi = [
    dsi_on_wt(:);
    dsi_on_hom(:);
    dsi_onoff_wt(:);
    dsi_onoff_hom(:)
];

group_labels = [
    repmat({'ON WT'},      numel(dsi_on_wt),     1);
    repmat({'ON KO'},      numel(dsi_on_hom),    1);
    repmat({'ON-OFF WT'},  numel(dsi_onoff_wt),  1);
    repmat({'ON-OFF KO'},  numel(dsi_onoff_hom), 1)
];

if ~isempty(all_dsi)
    figure;
    violinplot(all_dsi, group_labels);
    ylabel('DSI');
    title('ON vs ON-OFF DS cells (WT vs KO)');
    set(gca, 'FontSize', 14);
    box off;

    % Statistics: WT vs KO within ON and ON-OFF groups
    p_on_ttest      = NaN;
    p_on_ranksum    = NaN;
    p_onoff_ttest   = NaN;
    p_onoff_ranksum = NaN;

    % ON: WT vs KO
    if numel(dsi_on_wt) > 1 && numel(dsi_on_hom) > 1
        [~, p_on_ttest]   = ttest2(dsi_on_wt, dsi_on_hom);
        p_on_ranksum      = ranksum(dsi_on_wt, dsi_on_hom);
    end

    % ON-OFF: WT vs KO
    if numel(dsi_onoff_wt) > 1 && numel(dsi_onoff_hom) > 1
        [~, p_onoff_ttest] = ttest2(dsi_onoff_wt, dsi_onoff_hom);
        p_onoff_ranksum    = ranksum(dsi_onoff_wt, dsi_onoff_hom);
    end

    % Bonferroni correction for two comparisons (ON, ON-OFF) using ranksum p-values
    raw_p = [p_on_ranksum, p_onoff_ranksum];
    valid_idx = ~isnan(raw_p);
    p_corr = NaN(size(raw_p));
    p_corr(valid_idx) = raw_p(valid_idx) * sum(valid_idx);
    p_corr(p_corr > 1) = 1;

    % Print p-values to command window
    disp('ON DSI WT vs KO: [ttest2, ranksum, ranksum Bonferroni-corrected]');
    disp([p_on_ttest, p_on_ranksum, p_corr(1)]);
    disp('ON-OFF DSI WT vs KO: [ttest2, ranksum, ranksum Bonferroni-corrected]');
    disp([p_onoff_ttest, p_onoff_ranksum, p_corr(2)]);

    % Annotate significance stars above violins (using corrected ranksum p-values)
    hold on;

    % Helper to convert p-value to stars
    pvals_for_stars = p_corr;
    stars_on    = 'n.s.';
    stars_onoff = 'n.s.';

    if ~isnan(pvals_for_stars(1))
        if pvals_for_stars(1) < 0.001
            stars_on = '***';
        elseif pvals_for_stars(1) < 0.01
            stars_on = '**';
        elseif pvals_for_stars(1) < 0.05
            stars_on = '*';
        end
    end

    if ~isnan(pvals_for_stars(2))
        if pvals_for_stars(2) < 0.001
            stars_onoff = '***';
        elseif pvals_for_stars(2) < 0.01
            stars_onoff = '**';
        elseif pvals_for_stars(2) < 0.05
            stars_onoff = '*';
        end
    end

    % y-positions for stars
    if ~isempty(dsi_on_wt) || ~isempty(dsi_on_hom)
        y_on = max([dsi_on_wt(:); dsi_on_hom(:)]) + 0.05;
        text(1.5, y_on, stars_on, 'HorizontalAlignment', 'center', ...
             'FontSize', 14, 'FontWeight', 'bold');
    end

    if ~isempty(dsi_onoff_wt) || ~isempty(dsi_onoff_hom)
        y_onoff = max([dsi_onoff_wt(:); dsi_onoff_hom(:)]) + 0.05;
        text(3.5, y_onoff, stars_onoff, 'HorizontalAlignment', 'center', ...
             'FontSize', 14, 'FontWeight', 'bold');
    end

    hold off;
end


%% On cells polar plot
if isfield(data_wt, 'on_idx') && isfield(data_hom, 'on_idx') ...
        && ~isempty(data_wt.on_idx) && ~isempty(data_hom.on_idx)
    
    % WT ON cells
    theta_on_wt = atan2(data_wt.v(data_wt.on_idx), data_wt.u(data_wt.on_idx));
    r_on_wt     = data_wt.DSI_val(data_wt.on_idx);
    
    % HOM / KO ON cells
    theta_on_hom = atan2(data_hom.v(data_hom.on_idx), data_hom.u(data_hom.on_idx));
    r_on_hom     = data_hom.DSI_val(data_hom.on_idx);
    
    figure;
    pax = polaraxes;
    hold(pax, 'on');
    pax.ThetaTickLabel = {};
    rlim(pax, [0 1]);
    
    % WT ON cells in one color
    for ii = 1:numel(theta_on_wt)
        polarplot(pax, [0, theta_on_wt(ii)], [0, r_on_wt(ii)], ...
            'Color', [0 0 0 0.6], 'LineWidth', 1);
    end
    

    figure;
    pax = polaraxes;
    hold(pax, 'on');
    pax.ThetaTickLabel = {};
    rlim(pax, [0 1]);
    
    % HOM / KO ON cells in another color
    for ii = 1:numel(theta_on_hom)
        polarplot(pax, [0, theta_on_hom(ii)], [0, r_on_hom(ii)], ...
            'Color', [0.8 0 0 0.6], 'LineWidth', 1);
    end
    
    hold(pax, 'off');
end

%% PANEL L: violin plot with % of cells in a certain direction per condition.

% wt
all_counts_wt = [];
start_idx = 1;
end_idx = 0;
for i = 1:length(data_wt.FOV_idx)

    nFOV = data_wt.FOV_idx(i);
    end_idx = end_idx + nFOV;
    clust_dataset_i = clusteridx_remap(start_idx:end_idx);
    counts_i = histcounts(clust_dataset_i, 0.5:1:4.5);
    all_counts_wt = [all_counts_wt; counts_i/nFOV];
    start_idx = end_idx + 1; % update start index

end

% hom
all_counts_hom = [];
start_idx = 1;
end_idx = 0;
for i = 1:length(data_hom.FOV_idx)

    nFOV = data_hom.FOV_idx(i);
    end_idx = end_idx + nFOV;
    clust_dataset_i = clusteridx_remap_h(start_idx:end_idx);
    counts_i = histcounts(clust_dataset_i, 0.5:1:4.5);
    all_counts_hom = [all_counts_hom; counts_i/nFOV];
    start_idx = end_idx + 1; % update start index

end

figure; hold on;

x_spacing = 0.15;  % spacing between WT and Hom dots  
n_clusters = 4;

for c = 1:n_clusters
    % Get counts for this cluster
    wt_counts = all_counts_wt(:, c);
    hom_counts = all_counts_hom(:, c);

    % X positions
    x_wt = c - x_spacing;
    x_hom = c + x_spacing;

    % Plot dots
    scatter(repmat(x_wt, size(wt_counts)), wt_counts, 60, colors(c,:), 'filled', 'jitter','on', 'jitterAmount', 0.05);
    scatter(repmat(x_hom, size(hom_counts)), hom_counts, 60, colors(c,:), 'filled', 'jitter','on', 'jitterAmount', 0.05, 'Marker', 'diamond');
    

    % Plot mean lines
    plot([x_wt - 0.1, x_wt + 0.1], [mean(wt_counts), mean(wt_counts)], 'Color', 'k', 'LineWidth', 2);
    plot([x_hom - 0.1, x_hom + 0.1], [mean(hom_counts), mean(hom_counts)], 'Color', 'k', 'LineWidth', 2);
end

% labes ecc.
xlim([0.5, n_clusters + 0.5]);
xticks(1:n_clusters);
xticklabels({'N', 'D', 'V', 'T'});
ylabel('Neuron Count per FOV');
title('Cluster Counts per FOV (WT vs Hom)');
set(gca, 'FontSize', 12);
box on;
 % Customize axes
        ax = gca;
        ax.FontSize = 20;
        ax.Box = 'off';
        ax.LineWidth = 2;

p_vals = zeros(1, n_clusters);  % store p-values

for c = 1:n_clusters
    % Get counts for this cluster
    wt_counts = all_counts_wt(:, c);
    hom_counts = all_counts_hom(:, c);

    % X positions
    x_wt = c - x_spacing;
    x_hom = c + x_spacing;

    % Plot dots
    scatter(repmat(x_wt, size(wt_counts)), wt_counts, 60, colors(c,:), 'filled', 'jitter','on', 'jitterAmount', 0.05);
    scatter(repmat(x_hom, size(hom_counts)), hom_counts, 60, colors(c,:), 'filled', 'jitter','on', 'jitterAmount', 0.05, 'Marker', 'diamond');

    % Plot mean lines
    plot([x_wt - 0.1, x_wt + 0.1], [mean(wt_counts), mean(wt_counts)], 'Color', 'k', 'LineWidth', 2);
    plot([x_hom - 0.1, x_hom + 0.1], [mean(hom_counts), mean(hom_counts)], 'Color', 'k', 'LineWidth', 2);

    % Mann–Whitney U test (non-parametric)
   p_vals(c) = ranksum(wt_counts, hom_counts);

    % Optional: annotate significance with stars
    y_max = max([wt_counts; hom_counts]) + 0.05;
    if p_vals(c) < 0.001
        sig_label = '***';
    elseif p_vals(c) < 0.01
        sig_label = '**';
    elseif p_vals(c) < 0.05
        sig_label = '*';
    else
        sig_label = 'n.s.';
    end

    % Plot the significance text
    text(c, y_max, sig_label, 'HorizontalAlignment', 'center', 'FontSize', 14);
end


%%
% Make a grpath similar as above but have number of cells per cluster /
% total number of cells  - idea is to have a percentange of cells DS in a
%certain directuion per FOV.

FOVs_wt  = data_wt.FOV_idx_all;   % length = #FOVs, each value = total neurons in that FOV
FOVs_hom = data_hom.FOV_idx_all;

% --- WT ---
all_counts_wt = [];
start_idx = 1;
end_idx = 0;
for i = 1:length(data_wt.FOV_idx)

    nDS_thisFOV   = data_wt.FOV_idx(i);   % # DS cells (for slicing clusteridx_remap)
    nAll_thisFOV  = FOVs_wt(i);           % # all neurons in this FOV

    end_idx = end_idx + nDS_thisFOV;
    clust_dataset_i = clusteridx_remap(start_idx:end_idx);      % DS cluster labels in this FOV
    counts_i = histcounts(clust_dataset_i, 0.5:1:4.5);          % # DS cells per cluster in this FOV

    all_counts_wt = [all_counts_wt; counts_i / nAll_thisFOV];   % DS cells per cluster / all cells in FOV
    start_idx = end_idx + 1;
end

% --- HOM ---
all_counts_hom = [];
start_idx = 1;
end_idx = 0;
for i = 1:length(data_hom.FOV_idx)

    nDS_thisFOV   = data_hom.FOV_idx(i);
    nAll_thisFOV  = FOVs_hom(i);

    end_idx = end_idx + nDS_thisFOV;
    clust_dataset_i = clusteridx_remap_h(start_idx:end_idx);
    counts_i = histcounts(clust_dataset_i, 0.5:1:4.5);

    all_counts_hom = [all_counts_hom; counts_i / nAll_thisFOV];
    start_idx = end_idx + 1;
end


figure; hold on;

x_spacing = 0.15;  % spacing between WT and Hom dots  
n_clusters = 4;

for c = 1:n_clusters
    % Get counts for this cluster
    wt_counts = all_counts_wt(:, c);
    hom_counts = all_counts_hom(:, c);

    % X positions
    x_wt = c - x_spacing;
    x_hom = c + x_spacing;

    % Plot dots
    scatter(repmat(x_wt, size(wt_counts)), wt_counts, 60, colors(c,:), 'filled', 'jitter','on', 'jitterAmount', 0.05);
    scatter(repmat(x_hom, size(hom_counts)), hom_counts, 60, colors(c,:), 'filled', 'jitter','on', 'jitterAmount', 0.05, 'Marker', 'diamond');
    

    % Plot mean lines
    plot([x_wt - 0.1, x_wt + 0.1], [mean(wt_counts), mean(wt_counts)], 'Color', 'k', 'LineWidth', 2);
    plot([x_hom - 0.1, x_hom + 0.1], [mean(hom_counts), mean(hom_counts)], 'Color', 'k', 'LineWidth', 2);
end

% labes ecc.
xlim([0.5, n_clusters + 0.5]);
xticks(1:n_clusters);
xticklabels({'N', 'D', 'V', 'T'});
ylabel('Neuron Count per FOV');
title('Cluster Counts per FOV (WT vs Hom)');
set(gca, 'FontSize', 12);
box on;
 % Customize axes
        ax = gca;
        ax.FontSize = 20;
        ax.Box = 'off';
        ax.LineWidth = 2;

p_vals = zeros(1, n_clusters);  % store p-values

for c = 1:n_clusters
    % Get counts for this cluster
    wt_counts = all_counts_wt(:, c);
    hom_counts = all_counts_hom(:, c);

    % X positions
    x_wt = c - x_spacing;
    x_hom = c + x_spacing;

    % Plot dots
    scatter(repmat(x_wt, size(wt_counts)), wt_counts, 60, colors(c,:), 'filled', 'jitter','on', 'jitterAmount', 0.05);
    scatter(repmat(x_hom, size(hom_counts)), hom_counts, 60, colors(c,:), 'filled', 'jitter','on', 'jitterAmount', 0.05, 'Marker', 'diamond');

    % Plot mean lines
    plot([x_wt - 0.1, x_wt + 0.1], [mean(wt_counts), mean(wt_counts)], 'Color', 'k', 'LineWidth', 2);
    plot([x_hom - 0.1, x_hom + 0.1], [mean(hom_counts), mean(hom_counts)], 'Color', 'k', 'LineWidth', 2);

    % Mann–Whitney U test (non-parametric)
   p_vals(c) = ranksum(wt_counts, hom_counts);

    % Optional: annotate significance with stars
    y_max = max([wt_counts; hom_counts]) + 0.05;
    if p_vals(c) < 0.001
        sig_label = '***';
    elseif p_vals(c) < 0.01
        sig_label = '**';
    elseif p_vals(c) < 0.05
        sig_label = '*';
    else
        sig_label = 'n.s.';
    end

    % Plot the significance text
    text(c, y_max, sig_label, 'HorizontalAlignment', 'center', 'FontSize', 14);
end


%% Auxiliary funct

function rgb = hex2rgb(hex)
    if startsWith(hex, "#")
        hex = hex(2:end);
    end
    if length(hex) ~= 6
        error('hex2rgb:InvalidInput', 'Hex color must be a 6-digit string.');
    end
    r = hex2dec(hex(1:2));
    g = hex2dec(hex(3:4));
    b = hex2dec(hex(5:6));
    rgb = [r, g, b] / 255;
end



