function dsi = computeDSI(data, n_shuff, func, type_comput)

%{

Function to compute DSI based on different methods, for now is implemented
only the one based on Feller. After computing DSI does a permutation test
to get the statistical significance of  the found value and then reconstrut
the responses.

INPUT:
data = responses of a bar stimulus (obtained form DataGathering function) 
        the format of data is 'neuron*trials*direction*time'
n_shuff = number of times in which shuffling must be done in the
        permutation test
func = type of function to get a single value from computations, can be
        'mean' of 'max'
bool_test = true/false, if true progressively plot activity 

type_comput = 'vectsum', 'prefnull'

OUTPUT:
dsi = struct with info about computed DSI

EQ - Nov 2022
%}

%% Compute DSI

Nneuron = size(data,1);
Ntrials = size(data,2);
Ndirection = size(data,3);
% 8 directions (bars) vs 12 (gratings)
if Ndirection == 8
    angles = deg2rad(0:45:315);
else
    angles = deg2rad(0:30:330);
end
Ntime = size(data,4);

% Normalization
min_val = min(data,[],[2 3 4]);
max_val = max(data,[],[2 3 4]);
data_norm = (data-min_val)./(max_val - min_val);

% % Mean across trials
% trials_mean = squeeze(mean(data_norm, 2)); %neuron*direction*time


% Calculating max or mean of averaged responses
if strcmp(func,'max') == 1
    % Mean across trials
    trials_mean = squeeze(mean(data_norm, 2)); %neuron*direction*time
    response = max(trials_mean,[],3); % neuron*direction, max across time
elseif strcmp(func,'mean') == 1
    % Mean across trials
    trials_mean = squeeze(mean(data_norm, 2)); %neuron*direction*time
    response = mean(trials_mean,3); % neuron*direction, mean across time
elseif strcmp(func,'median') == 1
    response_max = max(data_norm,[],4);  %neuron*repetition*direction
    response = median(response_max,2); %neuron*direction
else
    disp('The input function is not supported, choose between mean and max and median')
end


% Compute DSI
% here you could add a choiche of which type of funct use to calculate DSI,
% uses Feller way opf computing DSI in case of bars and Sabbah in case of
% gratings

if strcmp(type_comput, "prefnull")

    [DSIs,PDs,vecTheta,vecSum] = getDSI_diff_sum (response, Nneuron, Ndirection, angles); % diff_sum DSI

elseif strcmp(type_comput, "vectsum")

    [DSIs,PDs,vecTheta,vecSum] = get_DSI_vect (response, angles); % vectorial sum 

end

%% Do permutation statistical test and compute DSI



shuff_DSIs=nan(size(DSIs,1),n_shuff);

parfor shuff=1:n_shuff
    shuff_data = data_norm;
    for neuron = 1:Nneuron
        for trial = 1:size(shuff_data,2)
            shuff_data(neuron,trial,:,:) = shuff_data(neuron,trial,randperm(size(shuff_data,3)),:); %shuffle directions
        end 
    end
   
    response_shuff = [];
    if strcmp(func,'max') == 1
        t_mean = squeeze(mean(shuff_data, 2));
        response_shuff = max(t_mean,[],3); % neuron*direction, max across time
    elseif strcmp(func,'mean') == 1
        t_mean = squeeze(mean(shuff_data, 2));
        response_shuff = mean(t_mean,3); % neuron*direction, mean across time
    elseif strcmp(func, 'median')
        % max per trial, then median across trials (no trial-mean first)
        response_max_shuff = max(shuff_data, [], 4);  % neuron x trial x direction
        response_shuff = median(response_max_shuff, 2); % neuron x direction
    else
        disp('The input function is not supported, choose between mean and max and median')
    end
    % Compute DSI
    if strcmp(type_comput, "prefnull")
        [DSIs_shuff,~] = getDSI_diff_sum (response_shuff, Nneuron, Ndirection, angles); % here you could add a choiche of which type of funct use to calculate DSI
        shuff_DSIs(:,shuff) = DSIs_shuff;
    elseif strcmp(type_comput, "vectsum")
        [DSIs_shuff,~] = get_DSI_vect(response_shuff, angles);
        shuff_DSIs(:,shuff) = DSIs_shuff
    end
end

% Calculate p-value
DSp(:)=sum(shuff_DSIs>repmat(DSIs,1,n_shuff),2)/double(n_shuff);
DSp = DSp';


% 
% fig
figure()
dscatter(DSIs, DSp);
colorbar()
xlabel("DSI of neuron");
ylabel("p value");
title("DSI Histogram");

%% Reconstruct cell activity
concat_data = permute(data_norm, [1 2 4 3]); %neurons x trials x time samples x dir
concat_data = reshape(concat_data, [Nneuron Ntrials Ndirection*Ntime]); 
cell_activity = squeeze(mean(concat_data, 2));

load('colormapsavefile.mat');

%fig
figure()
imagesc(cell_activity)
colormap(redblue)
xlabel('frames')
ylabel('# cells')
title(('Activity of all cells'))

%% Generate output

dsi = struct;

dsi.DSIs = DSIs;
dsi.PDs = PDs;
dsi.DSp = DSp;

dsi.response = response;
dsi.cell_activity =  cell_activity;

dsi.angles = angles;
dsi.vecTheta = vecTheta;
dsi.vecSum = vecSum;


end