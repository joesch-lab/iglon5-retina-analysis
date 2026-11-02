function PlotTopDSi(DSIs, Responses, angles, nBest, subsample_indexes, start_n)
%
% This function is used to plot TOP X best and TOP X worst DSI responses in a
% polar plot.
% 
% INPUTS:
%  
% DSIs: array of DSIs values
% Responses: array of Max of Avg responses for each direction 
% angles: angles orientation 
% nBest: X value for top X (e.g. top 5 DSIs)
% subsample_indexes: indexes of cells to include in teh subsmple (N x 1,
% double).
% 

 if ~exist('start_n')
     start_n = 1;
 end

 if ~exist('subsample_indexes','var')
     % third parameter does not exist, so default it to something
      subsample_indexes = false;
      new_DSI = DSIs;
      new_response = Responses;
      start_n = 0;
 else
     % Subsample the dataset
      new_DSI = DSIs(subsample_indexes,:); 
      new_response = Responses(subsample_indexes, :);  
 end


[sorted_vec, idx_vec] = sort(new_DSI, 'descend');

figure;
labels = [];
for i = start_n:(nBest+start_n)
    polarplot(deg2rad([angles angles(1)]), new_response(idx_vec(i),[1:8 1]));
    labels = [labels sprintf("Neuron %d, selectivity = %f", idx_vec(i), new_DSI(idx_vec(i)))];
    hold on;
end
legend(labels);
str = sprintf('Top %d neurons with largest vector sum', nBest);
title(str);



figure;
labels = [];
for i = size(idx_vec):-1:(size(idx_vec)-(nBest-1))
    polarplot(deg2rad([angles angles(1)]), new_response(idx_vec(i),[1:8 1]));
    labels = [labels sprintf("Neuron %d, selectivity = %f", idx_vec(i),new_DSI(idx_vec(i)))];
    hold on;
end
legend(labels);
str = sprintf('Bottom %d neurons with lowest vector sum', nBest);
title(str);

end

