%% Script to plot Spatial receptive field in time, used for figure of RF.  

clear;
% load example data wt
% Recording used for the figure: 20231129-162909 (the file names below carry this date)
load('<DATA_ROOT>/thy1jrgeco8.5/rf/rfs_of_<RECORDING_ID>_ 1_using_spks.mat');
load('<DATA_ROOT>/thy1jrgeco8.5/rf/dsi/dsi_<RECORDING_ID>.mat');
load('<DATA_ROOT>/thy1jrgeco8.5/rf/ds/ds_<RECORDING_ID>.mat');

%% plot in time the spatial rf
tot_neur = size(ds.centroids,1);
coords = ones(tot_neur,2).*[size(rf.splitrf{1,1}.spatial,1)/2,size(rf.splitrf{1,1}.spatial,1)/2]; 

norm_filter = normalize_filter(rf.filter, rf.filter_opt);
latencies = rf.filter_opt.latencies;

%plot_spatialRF_in_time(ds,dsi,coords,latencies,rf.splitrf,norm_filter,5,3);

%% plot profile of selected cell
ds_cells = dsi.idx_above_thr;
theta = dsi.vecTheta(ds_cells);
[u, v] = pol2cart(theta, ones(size(theta,1),1));

% get spatial rf
split_ds = rf.splitrf(1,ds_cells);
spatial = cellfun(@(x) x.spatial, split_ds, 'UniformOutput', false);
spatial = cat(3, spatial{:});

% alighn cells to then compute profile
aligned = align_and_average_matrices(u, v, spatial,1,zeros(size(spatial,3),1));

sel_cell =20;

% plot spatial profile
figure();
imagesc(aligned(:,:,sel_cell), [-0.4 0.4]);
axis square;
hold on 
quiver(50.5, 50.5,1*2, 0*2,10, 'k', 'AutoScale', 'on', 'LineWidth',4, 'MaxHeadSize',3);
colormap(flipud(othercolor("RdBu11")));
colorbar;
set(gca,'xtick',[])
set(gca,'ytick',[])


sel_aligned = aligned(:,:,sel_cell);
profile = squeeze(mean(sel_aligned(:,:,:), 1)); %20:80

% normalise profile by max
profile_norm = profile./max(profile);

figure();
plot(profile_norm, 'k', 'LineWidth', 2)
hold on
yline(0, '--', 'LineWidth', 2)
xlabel('x')
ylabel('Intensity')
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

%% hom

%clear;
% Recording used for the figure: 20240618-155159 (the file names below carry this date)
load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf/rfs_of_<RECORDING_ID>_ 1_using_spks.mat');
load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf/dsi/dsi_<RECORDING_ID>.mat');
load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf/ds/ds_<RECORDING_ID>.mat');


%% plot in time the spatial rf
tot_neur = size(ds.centroids,1);
 coords = ones(tot_neur,2).*[size(rf.splitrf{1,1}.spatial,1)/2,size(rf.splitrf{1,1}.spatial,1)/2]; 

norm_filter = normalize_filter(rf.filter, rf.filter_opt);
latencies = rf.filter_opt.latencies;

%plot_spatialRF_in_time(ds,dsi,coords,latencies,rf.splitrf,norm_filter,5,3);

%% plot profile of selected cell
ds_cells = dsi.idx_above_thr;
theta = dsi.vecTheta(ds_cells);
[u, v] = pol2cart(theta, ones(size(theta,1),1));

% get spatial rf
split_ds = rf.splitrf(1,ds_cells);
spatial = cellfun(@(x) x.spatial, split_ds, 'UniformOutput', false);
spatial = cat(3, spatial{:});

% alighn cells to then compute profile
aligned = align_and_average_matrices(u, v, spatial,1,zeros(size(spatial,3),1));

%%
%sel_cell =8; % previous one was cell 8
sel_cell =50;


% plot spatial profile
figure();
imagesc(aligned(:,:,sel_cell), [-0.4 0.4]);
axis square;
hold on 
quiver(50.5, 50.5,1*2, 0*2,10, 'k', 'AutoScale', 'on', 'LineWidth',4, 'MaxHeadSize',3);
colormap(flipud(othercolor("RdBu11")));
colorbar;
set(gca,'xtick',[])
set(gca,'ytick',[])


sel_aligned = aligned(:,:,sel_cell);
profile = squeeze(mean(sel_aligned(:,:,:), 1));

% normalise profile by max
profile_norm = profile./max(profile);

figure();
plot(profile_norm, 'k', 'LineWidth', 2)
hold on
yline(0, '--', 'LineWidth', 2)
xlabel('x')
ylabel('Intensity')
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;
