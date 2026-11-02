function chirps = compute_chirp_clustering(data, num_k, n_comp, QI_thr, base_val)
%{
    Function to compute chirps clustering as based on Baden et al. 2016

    INPUT:
    data = dataset of chirp responses, in the format neuron*trial*time
    base_val = input integer, number of frame from which calculate median
    to subtract baseline, default is 18
    QI_thr = Quality index threshold, default is 0.4
    n_comp = number of components for PCA


%}

%% Check input parameters 
% set default value of parameters where not passed into the func

 if ~exist('QI_thr','var') || isempty(QI_thr)
      QI_thr = 0.4;
 end
 if ~exist('base_val','var') || isempty(base_val)
      base_val = 18;
 end
 if ~exist('n_comp','var') || isempty(n_comp)
      n_comp = 15;
 end
  if ~exist('num_k','var') || isempty(num_k)
      num_k = 15;
 end

%% Process input data  

chirp_byrepeat = permute(data, [3 2 1]); %time*trial*neuron

baseline = median(chirp_byrepeat(1:base_val,:,:), [1,2]);
chirp_byrepeat = chirp_byrepeat - baseline;


% calculate median across trials and normalize to max 1
chirp_avg = squeeze(median(chirp_byrepeat, 2)); %median across trial dim
norms = max(abs(chirp_avg), [], 1); %max (abs) across time
chirp_avg = chirp_avg./norms;

%% Calculate quality index according to Baden (variance_time of mean_trials)/(mean_trials of variance_time)

num = std(mean(chirp_byrepeat(:,2:6,:), 2), 1, 1).^2;
den = mean(std(chirp_byrepeat(:,2:6,:), 1, 1).^2, 2);

chirp_qi_raw = squeeze(num./den);

sel_idx = chirp_qi_raw> QI_thr;

chirp_sel = chirp_avg(:, sel_idx)';

%%  dimensionality reduction Chirp

[coeff,score,latent,tsquared,explained,mu] = pca(chirp_sel, 'NumComponents', n_comp, 'Centered', false);

cutoff_dim = min(find(cumsum(explained)>95)); % keep 95% of variance explained

figure;
plot(cumsum(explained));
xlabel("Number of components");
ylabel("Variance explained");
title("Chirp PCA");
hold on 
xline(cutoff_dim, 'r')
yline(95, 'b')
hold off

chirp_red = chirp_sel*coeff(:,1:cutoff_dim); %neurons *reduced_dims


%% Run clustering with differnet numbers of clusters (K)
% using Gaussian Mixture Models
sigma = 'diagonal';
sharedCov = false;
replicates = 10;
regularization = 1e-5;
options = statset('MaxIter', 10000);
BIC_list = [];

clear gmfit;

for k = 1:num_k
    k
    gmfit{k} = fitgmdist(chirp_red, k, 'CovarianceType', sigma, ...
    'SharedCovariance', sharedCov, 'Replicates', replicates, ...
    'RegularizationValue', regularization,  'Start', 'plus', 'Options', options);
end

% plot shilouette value for gmfit?

%% plot BIC and select the K one with lowest BIC

%BIC_list = cellfun(@(x) getfield(x, 'BIC'), gmfit);
BIC_list = [];
for i = 1:numel(gmfit)
    if ~isempty(gmfit{i})
        BIC_list = [BIC_list gmfit{i}.BIC];
    end
end
[m, mi] = min(BIC_list);
figure;
plot(BIC_list);
ylabel('Normalized BIC');
xlabel('# of clusters');
title('Optimal number of clusters');


%% Run gmfit with k_in as input of user

% Ask for user input to select optimal number of clusters to run for the
% analysis:

kFound = false;
while kFound ~= true

    prompt = "What is the optimal k value? ";
    k = input(prompt)

    gmfit{k} = fitgmdist(chirp_red, k, 'CovarianceType', sigma, ...
    'SharedCovariance', sharedCov, 'Replicates', replicates, ...
    'RegularizationValue', regularization,  'Start', 'plus', 'Options', options);
    group_idx = cluster(gmfit{k}, chirp_red);

    % Plot members of clusters as 2d subplots (imagesc)
    % Some plots to check if the k number inserted is correct
    nCellsPerClust = zeros(k,1);
    for i = 1:k
        nCellsPerClust(i) = nnz(group_idx == i);
    end
    [~, sid] = sort(nCellsPerClust, 'descend');
    
    
    for i = 1:k
        if i > k; break; end;
    
        idx = group_idx == i;
    
        figure(20);
            subplot(round(k/4)+1,4,i);
    
        imagesc(chirp_sel(idx,:), [-1,1]);
         colormap(redblue);
        title(sprintf("n = %d", nnz(idx)));
            sgtitle("Chirps");
    
    end
    
    
    figure;
    hold on;
    cnt = 0;


    for id = 1:k
    
        subplot(round(k/4)+1,4,id);
        idx = group_idx == id;
        traces = chirp_sel(idx,:);
        avg = mean(traces, 1)';
        mean_traces{id,1} = avg;
        
        stds = std(traces, 0, 1)';
        std_traces{id,1} = stds; 
        hold on;
        plot(avg-stds, 'Color', 'k', 'LineWidth', 1); 
        plot(avg+stds, 'Color', 'k', 'LineWidth', 1);
        plot(avg, 'LineWidth', 2, 'Color', "k");
        title(sprintf("cluster %d, n = %d", id,nnz(group_idx == id)));
        ylim([-1 1]);
    xlim([1, size(chirp_sel, 2)]);
    end
    
    sgtitle("Cluster Means+-std");

    % display silhiuette values
    silhouetteValues = silhouette(chirp_red, group_idx);

        figure;
    title('Final Clusters after UMAP reduction');
    silhouette(chirp_red, group_idx);
    title('Silhouette Values');




    % Ask user if the k values is correct
    prompt = 'Do you confirm the k value inserted is correct?(true/false)';
    kFound = input(prompt) ;
    
end




%% Generate output

chirps = struct;

chirps.chirp_avg = chirp_avg;

chirps.chirp_qi_raw = chirp_qi_raw; 
chirps.chirp_sel = chirp_sel;
chirps.chirp_red = chirp_red;
chirps.BIC_list = BIC_list;
chirps.gmfit = gmfit;
chirps.chirps_not_norm = chirp_byrepeat; % time x rep x neu

% GMM
chirps.group_idx = group_idx;
chirps.k = k;
chirps.mean_traces = mean_traces;
chirps.sel_idx = sel_idx;
chirps.std_traces = std_traces;

% PCA
chirps.pca_coeff = coeff;
chirps.pca_scores = score;
chirps.pca_cutoff_dim = cutoff_dim;


end
