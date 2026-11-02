%MAIN CODE for computing direction selectivity.

% Eleonora Quiroli,
% Last update: 23/11/2022

% DATA INPUT: dataset obtained by DataGathering.mat function, saved as a
% variable named ds.

% Uses the following helper functions:
% computeDSI.m     | fuction that extracts DSI, DSp and mean responses

%% Input parameters
% All parameters that you would like to use to compute DSI should be set
% here

%clearvars -except 'ds' 'rf' 'all_ds'

% parameters for dsi func
num_shuff = 500;
func_for_dsi = 'mean'; % usually 'mean' for garting and 'max' for bars 

threshold_dsi = 0.05; % usual is 0.3 for bars Iglon5
threshold_dsp = 0.05;
fs = 10; %Sampling rate, default 10 Hz
n_clusters = 4; % number of clusters for k mean 


% here insert the parameters of the stimuli you want to analyse
% type_stim = 'big_bar'; % can be also 'grating' 'big_bar'
 speed = 200; % medium speed is 200, 100 and 400
% type_comput = 'prefnull'; %'vectsum';

type_stim = 'grating';
type_comput = 'vectsum';

% here in case of 'true' bool display some additional plotting
proggressively_acticity_plot = true; % if true plot cells that are significant

%% Compute dsi, do selection based on thr and do some plotting

% get dff
if strcmp(type_stim, "big_bar") 

        index = find(strcmp({ds.responses.type}, type_stim)==1); % find index of the stimulus
    for ii = 1: size(index,2)
        i_index= index(ii);
        if ds.responses(i_index).stim_data.options.specParams.speed == speed 
            dataset = ds.responses(i_index);
            %i_index
        end
    end

    data_dff = dataset.dff; % use the Dff calculated as default 

elseif strcmp(type_stim, 'grating')

    index = find(strcmp({ds.responses.type}, type_stim)==1); 
    data_dff  = ds.responses(index).dff;
    func_for_dsi = 'mean';
    type_comput = 'vectsum';


% % Calculate dff using static gratings
%     start_f_bg= 1; 
%     end_f_bg = (response.stim_data.options.specParams.initialPause)*fs; % end
%     %num of frames that are in Bg according to gratings, use stationary
%     %gratings as bg
%     F0 = median(response.F(:,:,:,start_f_bg:end_f_bg),4);
% 
%     response_dff = (response.F-F0)./F0;
%     stim_dur = (response.stim_data.options.stimulus_trial_t - response.stim_data.options.specParams.initialPause)*fs;
%     data_dff = response_dff(:,:,:,end_f_bg:(end_f_bg+stim_dur)); % in case of
%     % stationary gratings as bg    
end

%% Calculate DSI and threshold
disp('Computing dsi...')
disp('For stim type...')
disp(type_stim)

if strcmp(type_stim, "big_bar") 

    dsi = computeDSI(data_dff, num_shuff, func_for_dsi, type_comput);

elseif strcmp(type_stim, "grating") 

        dsi = computeDSI(data_dff, num_shuff, func_for_dsi, type_comput);
end

% Display above threshold cell activity
above_thr_DSI = dsi.DSIs > threshold_dsi;
above_thr_DSp = dsi.DSp < threshold_dsp;
idx_above_thr = find(above_thr_DSI.*above_thr_DSp);

%% Plot traces

% [sorted_vec, idx_vec] = sort(abs(data_norm(idxDSI)), 'descend');
% cel_above_thr = find(DSIs>thrDSI & DSp<threshold);


% In case of test, plot cells progressively
% 
% if bool_plot == true
% 
%     cmap = gray(10); 
%     cmap = cmap(end-Ntrials:end,:);
% 
%     neurons = idx_vec';
%     for n = 1:numel(neurons)
% 
%         h = figure;
%         nidx = cel_above_thr(idx_vec(n));
%         title(sprintf('Responses for neuron %d, Pvalue = %f, DSI = %f', nidx, DSp(nidx), DSIs(nidx)));
%         hold on;
% 
%         for t = 1:numTrials
%             plot(squeeze(concat_data_norm(nidx, t, :)), 'Color', cmap(t,:), 'LineWidth', 0.1, 'DisplayName', sprintf("Trial %d", t));
%             legend
%         end
%         plot(avg_concat_data(nidx,:), 'DisplayName', "Average trace", "LineWidth", 1, 'Color', 'b');
%         legend();
% 
%         for x = 1:numT:size(data_norm, 4)*size(data_norm, 3); xline(x, 'HandleVisibility','off'); end
% 
%         input("");
%         close(h);
%     end
% 
% end
% 


%% 

above_thr_cellactivity = dsi.cell_activity(idx_above_thr,:); 

%fig
figure()
imagesc(above_thr_cellactivity)
colormap(redblue)
xlabel('frames')
ylabel('# cells')
title(('Activity of direction selective cells'))

% Here there are some plot functions 
PlotTopDSi(dsi.DSIs, dsi.response, rad2deg(dsi.angles), 5, above_thr_DSp)

% Polar histogram of the PD
figure()
polarhistogram(dsi.vecTheta(idx_above_thr),15)
title("Polar-histogram DS cells");


dsi.idx_above_thr = idx_above_thr;

% convert theta in matlab coordinates 
dsi.vecTheta_matlab =  mod(pi - dsi.vecTheta, 2*pi);


%% Classify cells
% 
[silValue, clusteridx] = clusterDS(dsi.vecTheta(idx_above_thr), n_clusters, 'silhouette'); % K-means clustering
dsi.cluster_idx = clusteridx;

colors = lines(silValue.OptimalK);

% Polar plot cells on different colors based on PDs
above_thr_theta = dsi.vecTheta(idx_above_thr);
above_thr_vecsum = dsi.vecSum(idx_above_thr);
above_thr_mat = dsi.vecTheta_matlab (idx_above_thr);
% 
figure()
for ii = 1: silValue.OptimalK
    idx_clust = find(clusteridx==ii);
    for jj = 1: size(idx_clust)
    polarplot([0 above_thr_mat(idx_clust(jj))],[0 above_thr_vecsum(idx_clust(jj))], 'Color', colors(ii,:), 'LineWidth',2);
    hold on
    end
end
hold off
rticklabels({});
thetaticklabels({});

% Below thr polar plot
below_thr_DSI = dsi.DSIs < threshold_dsi;
below_thr_DSp = dsi.DSp < threshold_dsp;
idx_below_thr = find(below_thr_DSI.*below_thr_DSp);

below_thr_theta = dsi.vecTheta(idx_below_thr);
below_thr_vecsum = dsi.vecSum(idx_below_thr);


figure()
for jj = 1: size(below_thr_theta)
polarplot([0 below_thr_theta(jj)],[0 below_thr_vecsum(jj)], 'k-', 'LineWidth',2);
hold on
end
hold off
title('below thr data')
rticklabels({});
thetaticklabels({});
% 
% 
%%
% Plot a quiver map color coded
im_mean = mat2gray(ds.mean_image); %background image

coord = ds.centroids(idx_above_thr,:);
% [u , v] = pol2cart(above_thr_theta, above_thr_vecsum); %
% theta_matlab_coords = mod(pi - above_thr_theta, 2*pi);
[u , v] = pol2cart(above_thr_theta, ones(length(above_thr_theta))); %

figure(15); clf; % clears the figure
ax = axes;
imshow(im_mean); 
hold on
%scatter(ds.centroids(:,1), ds.centroids(:,2), 150,'.k'  )
for ii = 1: silValue.OptimalK
    idx_clust = find(clusteridx==ii);
    %scatter(coord(idx_clust,1),coord(idx_clust,2),150,'.b')
    quiver(coord(idx_clust,1),coord(idx_clust,2),-1*u(idx_clust),-1*v(idx_clust),0.25, "LineWidth",2, 'Color', colors(ii,:)) % needs to be multiplied twice by -1 to get correct orientation
 
end
hold off

%%
% Plot a quiver map color coded
im_mean = mat2gray(ds.mean_image); %background image

coord = ds.centroids(idx_above_thr,:);
% [u , v] = pol2cart(above_thr_theta, above_thr_vecsum); %
theta_matlab_coords = mod(pi - above_thr_theta, 2*pi);
[u , v] = pol2cart(theta_matlab_coords, ones(length(theta_matlab_coords))); %
% 
% figure(16); clf; % clears the figure
% ax = axes;
% imshow(im_mean); 
% hold on
% %scatter(ds.centroids(:,1), ds.centroids(:,2), 150,'.k'  )
% for ii = 1: silValue.OptimalK
%     idx_clust = find(clusteridx==ii);
%     %scatter(coord(idx_clust,1),coord(idx_clust,2),150,'.b')
%     quiver(coord(idx_clust,1),coord(idx_clust,2),u(idx_clust),-1*v(idx_clust),0.25, "LineWidth",2, 'Color', colors(ii,:)) % needs to be multiplied y by -1 to get correct orientation in imshow
%  
% end
% hold off


%% Plot activity ordered

cell_act = dsi.cell_activity((idx_above_thr),:);
ordered_ds = [];
figure()
for ii = 1: silValue.OptimalK
    idx_clust = find(clusteridx==ii);
    subplot(2,4,ii)
    imagesc(cell_act(idx_clust,:));
    ordered_ds = [ordered_ds; cell_act(idx_clust,:)];
    hold on
end
hold off
colormap(redblue)

figure()
imagesc(ordered_ds)
colormap(redblue)





