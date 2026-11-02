function [silValue clusteridx] = clusterDS(prefDirections, numClusters, evalmethod)
% Function to cluster DS cells into 4 main axes
% Based on Tiriac et al., 2022
%
% INPUT:
% prefDirections: angle of PD in rad (from computeDSIBars)
% numClusters: number of clusters for K-means
% 
% 

if length(prefDirections) >  numClusters
    
    % Get cartesian coordinates (assumes that vector's magnitude is 1)
    [x,y] = pol2cart(prefDirections, ones(length(prefDirections),1));
    
%     % Initialize sil value
%     silValue = nan(length(x),numClusters);
       
    % K- means clustering
    clusters = nan(length(x),numClusters-1);
    
    for k = 2:numClusters
        clust_k = kmeans([x,y],k);
        clusters(:,k-1) = clust_k;             
    end   
    
    % Evaluate clusters based on silhouette value
    silValue = evalclusters([x,y],clusters, evalmethod);    % e.g. 'silhouette'
    
    
    clusteridx = clusters(:, (silValue.OptimalK-1));
   
       
else 
    disp('The number of prefDirections is lower than the max mumber of clusters')   
end

end

