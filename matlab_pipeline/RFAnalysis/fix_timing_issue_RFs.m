% templates for aligning RFs are defined based on plot_al_temporal_RFs.m
clear;
load('receptive_fields/templates.mat', 'C');

path_rf_wt = '<DATA_ROOT>/thy1jrgeco8.5/rf/all_rf_wt.mat';
path_rf_hom = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf/all_rf_hom.mat';


data_hom = load(path_rf_hom).data;
data_wt = load(path_rf_wt).data;

%% get temporal RFs of good SNR cells:

% gaussian fit - get peak2noise
peak2noiselog_wt = {data_wt.gaussfit_data.peak2noise_log};
peak2noiselog_wt(cellfun(@isempty, peak2noiselog_wt)) = {0}; % Replace empty cells with zero
peak2noiselog_wt = cell2mat(peak2noiselog_wt);

peak2noiselog_hom = {data_hom.gaussfit_data.peak2noise_log};
peak2noiselog_hom(cellfun(@isempty, peak2noiselog_hom)) = {0}; % Replace empty cells with zero
peak2noiselog_hom = cell2mat(peak2noiselog_hom);


idx_wt = find(peak2noiselog_wt>15);
idx_hom = find(peak2noiselog_hom>15);

FOV_id_wt = data_wt.FOVs(idx_wt);
FOV_id_hom = data_hom.FOVs(idx_hom);

% temporal RFs 
split_wt  = data_wt.splitrf;
split_hom = data_hom.splitrf;

temporal_wt = nan(size(split_wt,2),length(split_wt{1,1}.temporal));
for i = 1:size(split_wt,2)
    temporal_wt(i,:) = split_wt{1,i}.temporal;
end
temporal_wt = temporal_wt(idx_wt,:);

temporal_hom = nan(size(split_hom,2),length(split_hom{1,1}.temporal));
for i = 1:size(split_hom,2)
    temporal_hom(i,:) = split_hom{1,i}.temporal;
end
temporal_hom = temporal_hom(idx_hom,:);

%% Get delta for wt and ko

nFOV_wt = max(unique(FOV_id_wt));

delta_wt_map = nan(1,nFOV_wt);
for ii = 1:nFOV_wt
    idx_i = find(FOV_id_wt == ii);
    temp_1 = temporal_wt(idx_i,:);
    delta_wt_map(1,ii) = -find_optimal_time_lag(temp_1, C);
end



nFOV_hom = max(unique(FOV_id_hom));

delta_hom_map = nan(1,nFOV_hom);
for ii = 1:nFOV_hom
    idx_i = find(FOV_id_hom == ii);
    temp_1 = temporal_hom(idx_i,:);
    delta_hom_map(1,ii) = -find_optimal_time_lag(temp_1, C);
end


%% Diplay shifted rf
%Per-cell integer lags (shiftTemporals needs integer samples)
deltas_wt = zeros(size(temporal_wt,1), 1);
for i = 1:numel(deltas_wt)
    deltas_wt(i) = round(delta_wt_map(FOV_id_wt(i)));
end
deltas_hom = zeros(size(temporal_hom,1), 1);
for i = 1:numel(deltas_hom)
    deltas_hom(i) = round(delta_hom_map(FOV_id_hom(i)));
end
shifted_wt  = shiftTemporals(temporal_wt,  deltas_wt);
shifted_hom = shiftTemporals(temporal_hom, deltas_hom);

% Plot 1: WT — shifted temporal RFs (heatmap)
figure;
imagesc(shifted_wt);
if exist('redblue','file') == 2
    colormap(redblue);
else
    colormap(parula);
end
colorbar;
title('WT — temporal RFs (good SNR, per-FOV shifted)');
xlabel('Time (bins)'); ylabel('Cell (row order = your idx\_wt order)');


% Plot 2: HOM (KO) — shifted temporal RFs (heatmap)
figure;
imagesc(shifted_hom);
if exist('redblue','file') == 2
    colormap(redblue);
else
    colormap(parula);
end
colorbar;
title('HOM (KO) — temporal RFs (good SNR, per-FOV shifted)');
xlabel('Time (bins)'); ylabel('Cell (row order = your idx\_hom order)');


%% save shift data 

save('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf/delta_shift_hom.mat','delta_hom_map');
save('<DATA_ROOT>/thy1jrgeco8.5/rf/delta_shift_wt.mat', 'delta_wt_map')


%% Auxlilary function:
% calculates the max correlation for each neuron and then finds the best
% delta_t for the entire sample
function delta_t = find_optimal_time_lag(temporals, templates)

n = size(temporals,1);
nt = size(templates, 1);

best_lags = nan(n,1);

for i = 1:n
    nlags = 20;
    xcorrs = nan(nt,1);
    lags = nan(nt,1);
    for j = 1:nt
        [r, l] = xcorr(temporals(i,:), templates(j, :), 25);
        [rbest, ibest] = max(abs(r)); %best lag and xcorr for this template
        xcorrs(j) = rbest;
        lags(j) = l(ibest);
    end
    [rbest, ibest] = max(abs(xcorrs)); %best xcorr across templates
    best_lags(i) = lags(ibest);
end

figure;
histogram(best_lags);
delta_t = mode(best_lags); % the most common lag across all cells is the ideal lag by which to shift this dataset.
end


function shifted = shiftTemporals(temps, deltas)

nN = size(temps,1);
nT = size(temps,2);

min_t = min(deltas);
max_t = max(deltas);

temps_shifted = zeros(nN, 200);
for idx = 1:nN
    temps_shifted(idx, 100+deltas(idx):100+deltas(idx)+nT-1) = temps(idx,:);
end


shifted = temps_shifted(:,100+max_t:100+nT-1+min_t);

end