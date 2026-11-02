% fig 1.

% example FOV for the retina display and alignment
clear;
% Recording used for the figure: 20231222-162812 (the file names below carry this date)
load('<DATA_ROOT>/thy1jrgeco8.5/dsi/dsi_<RECORDING_ID>.mat')
load('<DATA_ROOT>/thy1jrgeco8.5/ds/ds_<RECORDING_ID>.mat')


%% 

DSIs_abv_thr = dsi.DSIs(dsi.idx_above_thr);
DSp_abv_thr = dsi.DSp(dsi.idx_above_thr);
idxs= find((DSIs_abv_thr > 0.4) & (DSIs_abv_thr < 0.5));

u = ds.alignment.u_Aligned_ds(idxs);
v = ds.alignment.v_Aligned_ds(idxs);
% covert in polar coords
rho = sqrt(u.^2 + v.^2);     
theta = atan2(v, u);            
figure;
for k = 1:length(idxs)
    polarplot([0, theta(k)], [0, rho(k)], 'k-', 'LineWidth', 1.5); 
    hold on
end
% hide axis 
ax = gca; 
ax.ThetaTick = [];        
ax.RAxis.Visible = 'off'; 
ax.ThetaColor = 'none';   
ax.GridAlpha = 0;         

% selected neurons
polarplot([0, theta(9)], [0, rho(1)], 'r-', 'LineWidth', 1.5);
polarplot([0, theta(2)], [0, rho(2)], 'b-', 'LineWidth', 1.5);
polarplot([0, theta(5)], [0, rho(5)], 'm-', 'LineWidth', 1.5);
polarplot([0, theta(8)], [0, rho(8)], 'c-', 'LineWidth', 1.5);
%
% display in space where cells are
centroids_above_thr = ds.centroids(dsi.idx_above_thr,:);
centroids_sel = centroids_above_thr(idxs,:);
% Display them on the image
figure;
imshow(mat2gray(ds.mean_image))
hold on 
scatter(ds.centroids(:,1),ds.centroids(:,2),'y');
scatter(centroids_sel(9,1), centroids_sel(9,2),'r');
scatter(centroids_sel(2,1), centroids_sel(2,2),'b');
scatter(centroids_sel(5,1), centroids_sel(5,2),'m');
scatter(centroids_sel(8,1), centroids_sel(8,2),'c');
% 
% figure;
% imshow(mat2gray(ds.mean_image))
% hold on 
% scatter(ds.centroids(:,1),ds.centroids(:,2),'y');

%%  
if ~exist('clusteridx','var')
    [silValue, clusteridx] = clusterDS(dsi.vecTheta(dsi.idx_above_thr), 4, 'silhouette'); % K-means clustering
end
clusteridx_sel = clusteridx(dsi.aligned_ds.on_off_idxs);

% Plot activity ordered
% 
cell_act = dsi.aligned_ds.aligned_average_responses_on_off;
ordered_ds = [];
for ii = 1: 4
    idx_clust = find(clusteridx_sel==ii);
    ordered_ds = [ordered_ds; cell_act(idx_clust,:)];
    hold on
end
hold off

figure()
imagesc(ordered_ds)
colormap(flipud(gray))
ax=gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2; 
xlabel('frames')
ylabel('neuron ID')

%%
u = ds.alignment.u_Aligned_ds(dsi.aligned_ds.on_off_idxs);
v = ds.alignment.v_Aligned_ds(dsi.aligned_ds.on_off_idxs);
% covert in polar coords
rhoOnOff = sqrt(u.^2 + v.^2);     
thetaOnOff = atan2(v, u); 
% polarplot
colors = lines(4);
figure(2)
for ii = 1:4
    idx_clust = find(clusteridx_sel==ii);
    for jj = 1: size(idx_clust)
    polarplot([0 thetaOnOff(idx_clust(jj))],[0 rhoOnOff(idx_clust(jj))], 'Color', colors(ii,:), 'LineWidth',6);
    hold on 
    end
    disp(colors(ii,:))
end
hold off
rticklabels({});
thetaticklabels({});
ax = gca; 
ax.ThetaTick = [];        
ax.RAxis.Visible = 'off'; 
ax.ThetaColor = 'none';   
ax.GridAlpha = 0; 

theta_fig = dsi.vecTheta(dsi.idx_above_thr);
theta_fig = theta_fig(dsi.aligned_ds.on_off_idxs);
[u_fig , v_fig] = pol2cart(theta_fig, ones(length(theta_fig))); 
centroids_on_off = centroids_above_thr(dsi.aligned_ds.on_off_idxs,:);
% plot FOV
figure(3);
axs = axes;
imshow(mat2gray(ds.mean_image))
hold on
for ii = 1: 4
    idx_clust = find(clusteridx_sel==ii);
    quiver(centroids_on_off(idx_clust,1),centroids_on_off(idx_clust,2),u_fig(idx_clust),v_fig(idx_clust),0.25, "LineWidth",2, 'Color', colors(ii,:))
%     disp(colors(ii,:))
end
set(gca,'Ydir','reverse')
hold off

% figure;
% scatter(ds.alignment.x(dsi.idx_above_thr), ds.alignment.y(dsi.idx_above_thr), 'filled');
% quiver(ds.alignment.x(dsi.idx_above_thr),ds.alignment.y(dsi.idx_above_thr),ds.alignment.u_Aligned_ds,ds.alignment.v_Aligned_ds,0.25, "LineWidth",2, 'Color','k',  'HandleVisibility','off')
% set(gca,'Ydir','reverse')
% set(gca,'Xdir','reverse')

%% figure of responses and small polar plot

n_neu = [9,2,5,8]; % change here
angles = dsi.angles;

dff_sel = ds.responses(2).dff(dsi.idx_above_thr,:,:,:);
dff_sel = dff_sel(idxs,:,:,:);
dff_neur = dff_sel(n_neu, :,:,:);

% Normalization
min_val = min(dff_neur,[],[2 3 4]);
max_val = max(dff_neur,[],[2 3 4]);
data_norm = (dff_neur-min_val)./(max_val - min_val);
[num_neurons, num_repetitions, num_directions, num_frames] = size(data_norm);

% respones for polar plot
resp_abv_thr = dsi.response(dsi.idx_above_thr,:);
resp_sig = resp_abv_thr(idxs,:);
resp_neur = resp_sig(n_neu,:);

% Parameters
spacer_frames = 20; % Number of empty frames between directions
total_frames = num_directions * (num_frames + spacer_frames);

% Colors
lighter_color = [0.7, 0.7, 0.7]; % Light gray
darker_color = [0, 0, 0]; % Black

%figure
figure();
hold on;

% Loop over neurons
for neuron = 1:num_neurons
  
    subplot(1,3,[1 2]);
    combined_data = NaN(num_repetitions + 1, total_frames); % +1 for the average
    
    for direction = 1:num_directions
        start_idx = (direction - 1) * (num_frames + spacer_frames) + 1;
        end_idx = start_idx + num_frames - 1;
        
        for repetition = 1:num_repetitions
            combined_data(repetition, start_idx:end_idx) = data_norm(neuron, repetition, direction, :);
        end
        combined_data(end, start_idx:end_idx) = mean(data_norm(neuron, :, direction, :), 2); %avg
    end
   
    for repetition = 1:num_repetitions
        plot(combined_data(repetition, :), 'Color', lighter_color);
        hold on
    end
    plot(combined_data(end, :), 'Color', darker_color, 'LineWidth', 2);

    DSI_i = dsi.DSIs(dsi.idx_above_thr(n_neu(neuron)));
    DSp_i = dsi.DSp(dsi.idx_above_thr(n_neu(neuron)));
    cellIdx = dsi.idx_above_thr(n_neu(neuron));
    DSI_i = dsi.DSIs(cellIdx);
    DSp_i = dsi.DSp(cellIdx);
    
    % labels
    xlabel('Frames');
    ylabel('dF/F');
    title(sprintf('Neuron %d | DSI=%.3f | DSp=%.3g', n_neu(neuron), DSI_i, DSp_i));
    set(gcf, 'Position',  [1000, 800, 1200, 400])
    hold off;
    ax=gca;
    ax.FontSize = 20;
    ax.Box = 'off';
    ax.LineWidth = 2; 

    subplot(1,3,3);
    polarplot([angles angles(1)], resp_neur(neuron,[1:8 1]), 'LineWidth',2, "Color",'k');
    ax = gca;         
    ax.RAxis.Visible = 'off';   
    ax.GridAlpha = 0.3;     
     
    if neuron < num_neurons
        figure;
        hold on;
    end
end
hold off;


%% Same for hom 
%  
% clear;
% 
% load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/ds/ds_20240604-120149.mat')
% load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/dsi/dsi_20240604-120149.mat')

clear;

% Recording used for the figure: 20240618-130729 (the file names below carry this date)
load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/ds/ds_<RECORDING_ID>.mat')
load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/dsi/dsi_<RECORDING_ID>.mat')




DSIs_abv_thr = dsi.DSIs(dsi.idx_above_thr);
DSp_abv_thr = dsi.DSp(dsi.idx_above_thr);
idxs= find((DSIs_abv_thr > 0.4) & (DSIs_abv_thr < 0.5));

u = ds.alignment.u_Aligned_ds(idxs);
v = ds.alignment.v_Aligned_ds(idxs);
% covert in polar coords
rho = sqrt(u.^2 + v.^2);     
theta = atan2(v, u);            
figure;
for k = 1:length(idxs)
    polarplot([0, theta(k)], [0, rho(k)], 'k-', 'LineWidth', 1.5); 
    hold on
end
% hide axis 
ax = gca; 
ax.ThetaTick = [];        
ax.RAxis.Visible = 'off'; 
ax.ThetaColor = 'none';   
ax.GridAlpha = 0;         

% selected neurons
polarplot([0, theta(1)], [0, rho(1)], 'r-', 'LineWidth', 1.5);
polarplot([0, theta(2)], [0, rho(3)], 'b-', 'LineWidth', 1.5);
polarplot([0, theta(8)], [0, rho(5)], 'm-', 'LineWidth', 1.5);
polarplot([0, theta(6)], [0, rho(12)], 'c-', 'LineWidth', 1.5);
hold off

n_neu = [1,2,8,6]; % change here
angles = dsi.angles;

dff_sel = ds.responses(2).dff(dsi.idx_above_thr,:,:,:);
dff_sel = dff_sel(idxs,:,:,:);
dff_neur = dff_sel(n_neu, :,:,:);

% Normalization
min_val = min(dff_neur,[],[2 3 4]);
max_val = max(dff_neur,[],[2 3 4]);
data_norm = (dff_neur-min_val)./(max_val - min_val);
[num_neurons, num_repetitions, num_directions, num_frames] = size(data_norm);

% respones for polar plot
resp_abv_thr = dsi.response(dsi.idx_above_thr,:);
resp_sig = resp_abv_thr(idxs,:);
resp_neur = resp_sig(n_neu,:);

% Parameters
spacer_frames = 20; % Number of empty frames between directions
total_frames = num_directions * (num_frames + spacer_frames);

% Colors
lighter_color = [0.7, 0.7, 0.7]; % Light gray
darker_color = [0, 0, 0]; % Black

%figure
figure();
hold on;

% Loop over neurons
for neuron = 1:num_neurons
  
    subplot(1,3,[1 2]);
    combined_data = NaN(num_repetitions + 1, total_frames); % +1 for the average
    
    for direction = 1:num_directions
        start_idx = (direction - 1) * (num_frames + spacer_frames) + 1;
        end_idx = start_idx + num_frames - 1;
        
        for repetition = 1:num_repetitions
            combined_data(repetition, start_idx:end_idx) = data_norm(neuron, repetition, direction, :);
        end
        combined_data(end, start_idx:end_idx) = mean(data_norm(neuron, :, direction, :), 2); %avg
    end
   
    for repetition = 1:num_repetitions
        plot(combined_data(repetition, :), 'Color', lighter_color);
        hold on
    end
    plot(combined_data(end, :), 'Color', darker_color, 'LineWidth', 2);
    
    % labels
    xlabel('Frames');
    ylabel('dF/F');
    title(['Neuron ' num2str(n_neu(neuron)) ', DSI' ]);
    set(gcf, 'Position',  [1000, 800, 1200, 400])
    hold off;
    ax=gca;
    ax.FontSize = 20;
    ax.Box = 'off';
    ax.LineWidth = 2; 

    subplot(1,3,3);
    polarplot([angles angles(1)], resp_neur(neuron,[1:8 1]), 'LineWidth',2, "Color",'k');
    ax = gca;         
    ax.RAxis.Visible = 'off';   
    ax.GridAlpha = 0.3;     
     
    if neuron < num_neurons
        figure;
        hold on;
    end
end
hold off;

%% 
if ~exist('clusteridx','var')
    [silValue, clusteridx] = clusterDS(dsi.vecTheta(dsi.idx_above_thr), 4, 'silhouette'); % K-means clustering
end
clusteridx_sel = clusteridx(dsi.aligned_ds.on_off_idxs);

% Plot activity ordered
% 
cell_act = dsi.aligned_ds.aligned_average_responses_on_off;
ordered_ds = [];
for ii = 1: 4
    idx_clust = find(clusteridx_sel==ii);
    ordered_ds = [ordered_ds; cell_act(idx_clust,:)];
    hold on
end
hold off

figure(1)
imagesc(ordered_ds)
colormap(flipud(gray))
ax=gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2; 
xlabel('frames')
ylabel('neuron ID')

%%
DSIs_abv_thr = dsi.DSIs(dsi.idx_above_thr);
DSp_abv_thr = dsi.DSp(dsi.idx_above_thr);
idxs= find((DSIs_abv_thr > 0.4) & (DSIs_abv_thr < 0.5));

u = ds.alignment.u_Aligned_ds(idxs);
v = ds.alignment.v_Aligned_ds(idxs);
% covert in polar coords
rho = sqrt(u.^2 + v.^2);     
theta = atan2(v, u);            
figure;
for k = 1:length(idxs)
    polarplot([0, theta(k)], [0, rho(k)], 'k-', 'LineWidth', 1.5); 
    hold on
end
% hide axis 
ax = gca; 
ax.ThetaTick = [];        
ax.RAxis.Visible = 'off'; 
ax.ThetaColor = 'none';   
ax.GridAlpha = 0;         

% selected neurons
polarplot([0, theta(9)], [0, rho(1)], 'r-', 'LineWidth', 1.5);
polarplot([0, theta(2)], [0, rho(2)], 'b-', 'LineWidth', 1.5);
polarplot([0, theta(5)], [0, rho(5)], 'm-', 'LineWidth', 1.5);
polarplot([0, theta(8)], [0, rho(8)], 'c-', 'LineWidth', 1.5);
%
% display in space where cells are
centroids_above_thr = ds.centroids(dsi.idx_above_thr,:);
centroids_sel = centroids_above_thr(idxs,:);
% Display them on the image
figure;
imshow(mat2gray(ds.mean_image))
hold on 
scatter(ds.centroids(:,1),ds.centroids(:,2),'y');
scatter(centroids_sel(9,1), centroids_sel(9,2),'r');
scatter(centroids_sel(2,1), centroids_sel(2,2),'b');
scatter(centroids_sel(5,1), centroids_sel(5,2),'m');
scatter(centroids_sel(8,1), centroids_sel(8,2),'c');
% 


%%
u = ds.alignment.u_Aligned_ds(dsi.aligned_ds.on_off_idxs);
v = ds.alignment.v_Aligned_ds(dsi.aligned_ds.on_off_idxs);
% covert in polar coords
rhoOnOff = sqrt(u.^2 + v.^2);     
thetaOnOff = atan2(v, u); 
% polarplot

colors = lines(4);
plot_idxs = [1,4,2,3];
colors = colors(plot_idxs,:);
figure(2)
for ii = 1:4
    idx_clust = find(clusteridx_sel==ii);
    for jj = 1: size(idx_clust)
    polarplot([0 thetaOnOff(idx_clust(jj))],[0 rhoOnOff(idx_clust(jj))], 'Color', colors(ii,:), 'LineWidth',6);
    hold on 
    end
    disp(colors(ii,:))
end
hold off
rticklabels({});
thetaticklabels({});
ax = gca; 
ax.ThetaTick = [];        
ax.RAxis.Visible = 'off'; 
ax.ThetaColor = 'none';   
ax.GridAlpha = 0; 

theta_fig = dsi.vecTheta(dsi.idx_above_thr);
theta_fig = theta_fig(dsi.aligned_ds.on_off_idxs);
[u_fig , v_fig] = pol2cart(theta_fig, ones(length(theta_fig))); 
centroids_on_off = centroids_above_thr(dsi.aligned_ds.on_off_idxs,:);
% plot FOV
figure(3);
axs = axes;
imshow(mat2gray(ds.mean_image))
hold on
for ii = 1: 4
    idx_clust = find(clusteridx_sel==ii);
    quiver(centroids_on_off(idx_clust,1),centroids_on_off(idx_clust,2),u_fig(idx_clust),v_fig(idx_clust),0.25, "LineWidth",2, 'Color', colors(ii,:))
%     disp(colors(ii,:))
end
set(gca,'Ydir','reverse')
hold off


if ~exist('clusteridx','var')
    [silValue, clusteridx] = clusterDS(dsi.vecTheta(dsi.idx_above_thr), 4, 'silhouette'); % K-means clustering
end
clusteridx_sel = clusteridx(dsi.aligned_ds.on_off_idxs);

%% Plot activity ordered
% 
cell_act = dsi.aligned_ds.aligned_average_responses_on_off;
ordered_ds = [];
for ii = 1: 4
    idx_clust = find(clusteridx_sel==ii);
    ordered_ds = [ordered_ds; cell_act(idx_clust,:)];
    hold on
end
hold off

sorted_groups = sort(clusteridx_sel);

figure('Position', [200,300, 500,600]);
imagesc(ordered_ds)
colormap(flipud(gray))
colorbar;
ax=gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2; 
xlabel('frames')
ylabel('neuron ID')

hold on;
ax1 = gca;
ax1_pos = ax1.Position;


% Create small axes for group color bar
ax2 = axes('Position', [ax1_pos(1) - 0.08, ax1_pos(2), 0.05, ax1_pos(4)]);
imagesc(sorted_groups);
colormap(ax2, colors);
set(ax2, 'YTick', [], 'XTick', []);
ylabel(ax2, 'Group');


%% Plot same as wt

% if group idx = 1 circshif in positon 6
% if group idx = 2 circshif in positon 2
% if group idx = 3 circshif in positon 4
% if group idx = 4 circshif in positon 8


cirshift_ordered_ds = [];
for ii = 1:size(sorted_groups, 1)

    data_i = ordered_ds(ii,:);

    idx_grp = sorted_groups(ii);
    if idx_grp == 1
        cirshift_ordered_ds(ii,:) = circshift(data_i,714); % hard coded value to have same plot as wt
    end
    if idx_grp == 2
        cirshift_ordered_ds(ii,:) = circshift(data_i,714);
    end
    if idx_grp == 3
        cirshift_ordered_ds(ii,:) = circshift(data_i,714);
    end
       if idx_grp == 4
        cirshift_ordered_ds(ii,:) = circshift(data_i,714);
    end


end
% figure;
% imagesc(cirshift_ordered_ds)

% then plot 1,3,4,2 with color blue,orange,yellow,purple
% desired cluster order in the plot
cluster_order = [1 3 4 2];

% rows of cirshift_ordered_ds / sorted_groups in the order 1,3,4,2
row_order = [];
for kk = 1:numel(cluster_order)
    row_order = [row_order; find(sorted_groups == cluster_order(kk))];
end

cirshift_ordered_ds_reordered = cirshift_ordered_ds(row_order, :);
groups_reordered              = sorted_groups(row_order);

% ---- plot reordered, circshifted activity ----
figure('Position', [200,300, 500,600]);
imagesc(cirshift_ordered_ds_reordered)
colormap(flipud(gray))
colorbar;
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;
xlabel('frames')
ylabel('neuron ID')

hold on;
ax1     = gca;
ax1_pos = ax1.Position;

% ---- group color bar: clusters 1,3,4,2 -> blue, orange, yellow, purple ----
% define colors in the order of cluster_order = [1 3 4 2]
colors = lines(4);

% map actual cluster IDs (1,3,4,2) to indices 1..4 for the colormap
group_idx_for_col = zeros(size(groups_reordered));
for kk = 1:numel(cluster_order)
    group_idx_for_col(groups_reordered == cluster_order(kk)) = kk;
end

% small axes for the colored group bar
ax2 = axes('Position', [ax1_pos(1) - 0.08, ax1_pos(2), 0.05, ax1_pos(4)]);
imagesc(group_idx_for_col);
colormap(ax2, colors);
set(ax2, 'YTick', [], 'XTick', []);
ylabel(ax2, 'Group (1,3,4,2)');


