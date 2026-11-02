% Main script for computing chirp analysis
%{
 This script is used for the analysis of single datasets, without
 comparison.
 
 It allows:
 1) Take a dataset of multiple FOV of same mouse line or a single FOV
 2) get chirp clustering according to Baden et al., 2016 (uses function
 compute_chirp_clustering.m)
 3) Do some plots to vissualyy inspect the clusters one by one
 4) Do a test to check the robustness of the clustering method   
    
 Data inputs are a structure of concatenated ds, these can be obtained
 from generate_dataset, or concatenated outputs of generate_dataset. These
 last ones for now must be concatenated manually.
 The data input can also be a single datset.
%}
%% Settings of initial parameters

% parameters for chirps analysis
QI_threshold = 0.45; % Baden et al., 2016 is 0.45 
numComponentPCA = 20; % Before it was 15 components
num_k = 10;%45; %e.g 25, number of k for Gaussian Mixture Model

% inital data must be in the form of concatenated datasets (ds)
%data = data_wt;

%% Run chirps

% get input data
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

% compute chirps
chirps = compute_chirp_clustering(data_chirps, num_k, numComponentPCA, QI_threshold);

%% Display some plottings, plot every cluster progressively

if isfile('chirp_waveform.mat')
    load('chirps/chirp_waveform.mat'); % Load waveform
else
    disp('There is no waveform saved as chirps\chirp_waveform.mat. You can reconstruct the waveform by running the function reconstructChirp.m')
    
end

ordered_chirps = nan(0,size(chirps.chirp_sel,2));

% Plot every element of a cluster
for i = 1:chirps.k
    if i > chirps.k; break; end;

    idx = chirps.group_idx == i;

     h = figure;
         
     subplot(2,1,1);
     imagesc(chirps.chirp_sel(idx,:), [-1,1]);
     colormap(redblue);
     title(sprintf("cluster %d, n = %d", i,nnz(chirps.group_idx == i)));
     ordered_chirps = [ordered_chirps; chirps.chirp_sel(idx,:)];
     
     subplot(2,1,2);
     plot(chirp_waveform, 'LineWidth',1.5)
     
%      if save_fig == true
%         txt = sprintf('%s\\Bars3_cluster_%d.pdf',path,i);
%         saveas(gcf, txt)
%         
%      else
        input("");
        close(h);
     end   
% end

%% Plot every element of a cluster

load('chirps/chirp_waveform.mat');
x_waveform = 1:1:size(chirp_waveform,2);
x_waveform = x_waveform./10;

for i = 1:chirps.k
    if i > chirps.k; break; end;

    idx = chirps.group_idx == i;
    mean_t = cell2mat(chirps.mean_traces(i,1));
    std_t = cell2mat(chirps.std_traces(i,1));

    x      = 0;   % Screen position
    y      = 0;   % Screen position
    width  = 600; % Width of figure
    height = 250; % Height of figure (by default in pixels)


     h = figure('Position', [x y width height]);
     subplot(4,1,[1,2,3])
     plot(mean_t, 'k','LineWidth',3)
     title(sprintf("cluster %d, n = %d", i,nnz(chirps.group_idx == i)));
     hold on 
     plot(mean_t - std_t, 'k','LineWidth',1)
     plot(mean_t + std_t, 'k','LineWidth',1)
     ax=gca;
     ax.FontSize = 20;
     ax.Box = 'off';
     ax.LineWidth = 2;
    

     subplot(4,1,4)
     plot(x_waveform, chirp_waveform, 'Color',[128 128 128]/255, 'LineWidth',2)
     set(gca,'XTick',[])
     set(gca,'YTick',[])
     set(gca,'Visible','off')

        input("");
        close(h);
end   


%% Split in ON OFF cells

[out_peaks_ON, out_peaks_OFF] = getPercentageONOFF(chirps.chirp_sel, 1, 3, 2, 10, chirp_waveform);

%% Take randomnly a subsample of the dataset, and check if clusters in A are the same as in B
% n_rand is 75% of the sample

n_rand = round((size(data_chirps,1)*50)/100);
rand_idx = randsample(size(data_chirps,1), n_rand);
data_sub_1 = data_chirps(rand_idx,:,:);
data_sub_2 =  data_chirps;
data_sub_2(rand_idx,:,:) = [];

% run main script to compare two datasets
dff_mut = data_sub_1;
dff_wt = data_sub_2;
main_chirps_analysis_compare_ds 




