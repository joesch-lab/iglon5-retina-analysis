% This is the main script to run in case you want to compare chirp
% responses of two differents datasets (e.g mutant and wt)
% The clustering of chirps responses is done together and then they are separated based on which dataset they belong to.

% The index that saves info if a certain data is mutant is equal to 1, if
% it is wt is equal to 0.

% You need to load
% data_mut, data_wt, dsi_mut, dsi_wt

%% Here you can set the inputs
% parameters for chirps analysis
clear;
QI_threshold = 0.45; % Baden et al., 2016 is 0.45 
numComponentPCA = 20; % Before it was 15 components
num_k = 30; %e.g 45, number of k for Gaussian Mixture Model

%thr for direction selective chirp comparison
PValue_thr = 0.05;
DSI_thr = 0.3;
% 
data_mut = load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/ds/grouped_data/all_ds_IGLON5_hom.mat').data;
data_wt = load('<DATA_ROOT>/thy1jrgeco8.5/ds/grouped_data/ds_thy1jrgeco8_5_ctr.mat').data;
dsi_mut = load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/dsi/grouped_data/all_dsi_IGLON5_hom.mat').data;
dsi_wt = load('<DATA_ROOT>/thy1jrgeco8.5/dsi/grouped_data/all_dsi_Thy1JRGECO8_5.mat').data;
% 

% data_mut = ds_mut;
% data_wt = ds_wt;
% IMPORTANT - FOR wt and hom use 14 clusters in IgLON5

%% Get data and set if mut (1) or wt (0)
if ~exist('dff_mut', 'var') &&  ~exist('dff_wt', 'var')
    dff_mut = get_chirps_dff(data_mut);
    dff_wt = get_chirps_dff(data_wt);
end
n_cells_mut = size(dff_mut,1);
n_cells_wt = size(dff_wt,1);
bool_mut = [ones(n_cells_mut,1); zeros(n_cells_wt,1)];

% concatenate mut above wt3

all_dff = [dff_mut; dff_wt];

% compute chirps
chirps = compute_chirp_clustering(all_dff, num_k, numComponentPCA, QI_threshold);


%% display averaged trace for chirp stim

if isfile('chirps/chirp_waveform.mat')
    load('chirp_waveform.mat'); % Load waveform
else
    disp('There is no waveform saved as chirps\chirp_waveform.mat. You can reconstruct the waveform by running the function reconstructChirp.m')
    
end

chirps_avg_mut = chirps.chirp_avg(:,1:size(dff_mut,1))';
chirps_avg_wt = chirps.chirp_avg(:,size(dff_mut,1)+1:end)';

% select only the neurons based 10on slectivity index
sel_mut = chirps.sel_idx(1:size(dff_mut,1),:);
sel_wt = chirps.sel_idx(size(dff_mut,1)+1:end,:);

figure()

subplot(4,1,[1 2 3]);
stdshade(chirps_avg_mut(sel_mut,:),0.3,'r')
hold on
stdshade(chirps_avg_wt(sel_wt,:),0.3,'k')
hold off
xlabel('frames')
ylabel('norm activity')
legend('','mut','','wt')


% Customize axes
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

subplot(4,1,[4]);
plot(chirp_waveform, 'LineWidth',1.5)

% Customize axes
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';



%% generate some plots to compare wt and mut
% plot activity of only mut
idx_mut = find(chirps.sel_idx(1:n_cells_mut, 1));
idx_wt = find(chirps.sel_idx(n_cells_mut+1:end, 1));

num_sel_mut = size(idx_mut,1);
num_sel_wt = size(idx_wt,1);

% group and plot 
[clust_activity_mut, idx_for_clust_mut] = getclustactivity(1, num_sel_mut, chirps);
[clust_activity_wt, idx_for_clust_wt] = getclustactivity(num_sel_mut+1,num_sel_mut+num_sel_wt, chirps);



% get variables to use for plotting
names_field = fieldnames(clust_activity_mut);
count = 0;
for ii = 1:length(fieldnames(clust_activity_mut))

    i_field = names_field(ii);
    if ii == 1
        all_activity_mut = getfield(clust_activity_mut,string(i_field));
        all_activity_wt = getfield(clust_activity_wt,string(i_field));
        scale_mut = zeros(size(getfield(clust_activity_mut,string(i_field)),1),1);
        scale_wt = zeros(size(getfield(clust_activity_wt,string(i_field)),1),1);
    else    
        all_activity_mut = [all_activity_mut; getfield(clust_activity_mut,string(i_field))];
        all_activity_wt = [all_activity_wt; getfield(clust_activity_wt,string(i_field))];
        count = count + 1;
        scale_mut = [scale_mut; count*ones(size(getfield(clust_activity_mut,string(i_field)),1),1)];
        scale_wt = [scale_wt; count*ones(size(getfield(clust_activity_wt,string(i_field)),1),1)];
       
    end
end

figure();
   ax1 = subplot(8,5,[1:4;6:9;11:14;16:19;21:24;26:29;31:34;36:39])
    imagesc(all_activity_mut)
    colormap(ax1, redblue)
    xlabel('Frames')

    ylabel('# cells')
    title('Activity all cells mut')
   ax2 =subplot(8,5,[5;10;15;20;25;30;35;40])
    imagesc(scale_mut)
    colormap(ax2, lines)
    set(gca, 'XTick',[])
    set(gca, 'XTickLabel',[])
    set(gca, 'YTick',[])
    set(gca, 'YTickLabel',[])

figure();
   ax1 = subplot(8,5,[1:4;6:9;11:14;16:19;21:24;26:29;31:34;36:39])
    imagesc(all_activity_wt)
    colormap(ax1, redblue)
    xlabel('Frames')
    ylabel('# cells')
    title('Activity all cells wt')
   ax2 =subplot(8,5,[5;10;15;20;25;30;35;40])
    imagesc(scale_wt)
    colormap(ax2, lines)
    set(gca, 'XTick',[])
    set(gca, 'XTickLabel',[])
    set(gca, 'YTick',[])
    set(gca, 'YTickLabel',[])


%% Display bar plot
size_clust_mut = zeros(length(fieldnames(clust_activity_mut)),1);
size_clust_wt = zeros(length(fieldnames(clust_activity_wt)),1);

for ii = 1:length(fieldnames(clust_activity_mut))
    i_field = names_field(ii);
    i_size_mut = size(getfield(clust_activity_mut,string(i_field)));
    i_size_wt = size(getfield(clust_activity_wt,string(i_field)));
    if ~isempty(i_size_mut)
        size_clust_mut(ii,1) = i_size_mut(1);
    end
    if ~isempty(i_size_wt)
        size_clust_wt(ii,1) = i_size_wt(1);
    end
end

size_clust_mut_perc = (size_clust_mut.*100)./sum(size_clust_mut);
size_clust_wt_perc = (size_clust_wt.*100)./sum(size_clust_wt);

figure() 
bh = bar([size_clust_wt_perc size_clust_mut_perc]);
xlabel('Clusters')
ylabel('Percentages')
bh(1).FaceColor = 'k'; 
bh(2).FaceColor = 'r';
ax=gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

%% Average each cluster
num_clusters = chirps.k;
wt_means = zeros(num_clusters, 300);
mut_means = zeros(num_clusters, 300);

for ii = 1:num_clusters

    i_field = names_field(ii);

    act_mut = getfield(clust_activity_mut,string(i_field));
    act_ctr = getfield(clust_activity_wt,string(i_field));

    size_mut = size(act_mut,1);
    size_ctr = size(act_ctr,1);

   % Determine the smaller size between mut and WT
    size_f = min(size_mut, size_ctr);

     % Randomly sample the larger dataset to match the smaller dataset size
    if size_mut > size_ctr
        % Sample WT normally and randomly sample mutant
        sampled_mut = act_mut(randperm(size_mut, size_f), :);
        sampled_ctr = act_ctr;  
    else
        % Sample mutant normally and randomly sample WT
        sampled_ctr = act_ctr(randperm(size_ctr, size_f), :);
        sampled_mut = act_mut;  
    end

    % Compute the average for each cluster
    wt_means(ii,:) = mean(sampled_ctr,1);  % Mean of WT for this cluster
    mut_means(ii,:) = mean(sampled_mut,1); % Mean of mutant for this cluster
end
%%
% Plotting the mean activity across 300 time points for each cluster
figure;
t = tiledlayout('flow');  % Or you can use a square layout, for example: tiledlayout(ceil(sqrt(num_clusters)), ceil(sqrt(num_clusters)))

for ii = 1:num_clusters
    nexttile;
    % Plot WT and Mutant means for the current cluster
    plot(1:300, wt_means(ii, :), 'k', 'DisplayName', 'WT');   % WT in blue
    hold on;
    plot(1:300, mut_means(ii, :), 'r', 'DisplayName', 'Mutant'); % Mutant in red
    hold off;
    
    % Label the subplot
    title(['Cluster ', num2str(ii)]);
    xlabel('Time Points');
    ylabel('Mean Activity');
    legend('Location', 'best');  % Show legend in the best position
end

% Add an overall title for the figure
sgtitle('Comparison of Mean Activity for WT and Mutant across Clusters');

    
    


%% Show activity of only DS cells

[DSI_mut, DSp_mut] = get_all_dsi_and_dsp(dsi_mut);
[DSI_wt, DSp_wt] = get_all_dsi_and_dsp(dsi_wt);

%select idxs above threshold
above_thr_dsi_mut = DSI_mut > DSI_thr & DSp_mut < PValue_thr;
above_thr_dsi_wt = DSI_wt > DSI_thr & DSp_wt < PValue_thr; 
sel_chirps_dff_mut = dff_mut(above_thr_dsi_mut,:,:);
sel_chirps_dff_wt = dff_wt(above_thr_dsi_wt,:,:); %CHECK THIS AGAIN< IT MAY BE WRONG!!!!!!!

% display average chirp response

figure()

subplot(4,1,[1 2 3]);
stdshade(chirps_avg_mut(above_thr_dsi_mut,:),0.3)
hold on
stdshade(chirps_avg_wt(above_thr_dsi_wt,:),0.3,'k')
hold off
xlabel('frames')
ylabel('norm activity')
legend('','mut','','ctr')

% Customize axes
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

subplot(4,1,[4]);
plot(chirp_waveform, 'LineWidth',1.5)

% no DS
figure()

subplot(4,1,[1 2 3]);
stdshade(chirps_avg_mut(~above_thr_dsi_mut,:),0.3)
hold on
stdshade(chirps_avg_wt(~above_thr_dsi_wt,:),0.3,'k')
hold off
xlabel('frames')
ylabel('norm activity')
legend('','mut','','ctr')

% Customize axes
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

subplot(4,1,[4]);
plot(chirp_waveform, 'LineWidth',1.5)

%% Sort chirps by DSI
% get DS cells
DSIs_abvThr_mut = DSI_mut(above_thr_dsi_mut);
DSIs_abvThr_wt = DSI_wt(above_thr_dsi_wt);

% sort them by dsi
[ss_mut,DSIs_abvThr_mut_sort] = sort(DSIs_abvThr_mut);
[ss_wt,DSIs_abvThr_wt_sort] = sort(DSIs_abvThr_wt);

chirp_dsi_mut = chirps_avg_mut(above_thr_dsi_mut,:);
chirp_dsi_wt = chirps_avg_wt(above_thr_dsi_wt,:);


figure();
imagesc(chirp_dsi_mut(DSIs_abvThr_mut_sort,:))
colormap('redblue')
title('chirp resp ds sorted (ascend) - mut')

figure();
imagesc(chirp_dsi_wt(DSIs_abvThr_wt_sort,:))
colormap('redblue')
title('chirp resp ds sorted (ascend) - ctr')

% not DS cells
figure();
imagesc(chirps_avg_mut(~above_thr_dsi_mut,:))
colormap('redblue')
title('chirp resp ds sorted (ascend) - mut')

figure();
imagesc(chirps_avg_wt(~above_thr_dsi_wt,:))
colormap('redblue')
title('chirp resp ds sorted (ascend) - ctr')


%% Save data for further analysis
chirps_data = struct();

% chirps data - no QI selection
chirps_data.chirps_avg_mut = chirps.chirp_avg(:,1:n_cells_mut);
chirps_data.chirps_avg_wt = chirps.chirp_avg(:,(n_cells_mut+1):(n_cells_mut+n_cells_wt));
chirps_data.chirps_qi_mut = chirps.chirp_qi_raw(1:n_cells_mut,1);
chirps_data.chirps_qi_wt = chirps.chirp_qi_raw((n_cells_mut+1):(n_cells_mut+n_cells_wt),1);
chirps_data.not_norm_hom = chirps.chirps_not_norm(:,:,1:n_cells_mut);
chirps_data.not_norm_wt = chirps.chirps_not_norm(:,:,(n_cells_mut+1):(n_cells_mut+n_cells_wt));
chirps_data.sel_idx_hom = chirps.sel_idx(1:n_cells_mut,1);
chirps_data.sel_idx_wt = chirps.sel_idx((n_cells_mut+1):(n_cells_mut+n_cells_wt),1);

% chirp data - after QI selection
chirps_data.group_idx_hom = chirps.group_idx(1:num_sel_mut,1);
chirps_data.group_idx_wt = chirps.group_idx((1+num_sel_mut):(num_sel_mut+num_sel_wt),1);

% DSI data
chirps_data.DSI_mut = DSI_mut;
chirps_data.DSI_wt = DSI_wt;
chirps_data.DSp_mut = DSp_mut;
chirps_data.DSp_wt = DSp_wt;

% IDX for FOV
idxs_FOV_mut = [];
for ii = 1:size(dsi_mut,1)
    siz_i = size(dsi_mut(ii).DSIs,1);
    idxs_FOV_mut = [idxs_FOV_mut; (zeros(siz_i,1)+ii)];
end

idxs_FOV_wt = [];
for ii = 1:size(dsi_wt,1)
    siz_i = size(dsi_wt(ii).DSIs,1);
    idxs_FOV_wt = [idxs_FOV_wt; (zeros(siz_i,1)+ii)];
end

chirps_data.idxs_FOV_mut = idxs_FOV_mut;
chirps_data.idxs_FOV_wt = idxs_FOV_wt;


save('<DATA_ROOT>/Fezf1_project/chirp_data_wt_hom_fezf1.mat', 'chirps_data', '-v7.3')


%% Auxiliary functions

function data_chirps = get_chirps_dff(data)    
    % function to get from the dataset all .dff of chirps stimuli
    data_chirps = [];
    for ii = 1: size(data,1)
        i_response = data(ii).responses;
        for jj = 1 : size(i_response,2)
            if string(i_response(jj).type) == 'full_field_flash'
                i_chirps = i_response(jj).dff;
                data_chirps = [data_chirps; i_chirps];
            end
        end
    end
end


function  [out_clustered_activity, out_indexes] = getclustactivity(in_begin, in_end, chirps)
% function to get activity of cells belonging to single clusters    
    out_clustered_activity = struct();
    out_indexes = struct();
    clust_n = 0;
    for ii = 1:chirps.k
        
        if ii > chirps.k; break; end;
    
        idx = chirps.group_idx == ii;
       
        clust_n = clust_n + 1; 
        idx = idx(in_begin:in_end, 1);
        indexes_clust_elements = find(idx);
        sub_chirps = chirps.chirp_sel(in_begin:in_end,:);
    
        out_clustered_activity = setfield(out_clustered_activity,strcat('c',string(clust_n)),sub_chirps(idx,:));
        out_indexes = setfield(out_indexes,strcat('c',string(clust_n)),indexes_clust_elements);
    end
end


function [dsi, dsp] = get_all_dsi_and_dsp(all_dsi)
    % function to collect all dsi and all dsp
    dsi = [];
    dsp = [];
    for jj = 1: size(all_dsi,1)
        if jj == 1
            dsi = all_dsi(jj).DSIs;
            dsp = all_dsi(jj).DSp;
        else
            dsi = [dsi; all_dsi(jj).DSIs];
            dsp = [dsp; all_dsi(jj).DSp]; 
        end
    end
end