%%
clear;
%load('<DATA_ROOT>/chirp_data_wt_hom_igLON5.mat');
load('<DATA_ROOT>/Fezf1_project/chirp_data_wt_hom_fezf1.mat')
%info about retina
wt_id_retina = [2,3,1,3,3,2,1];
wt_id_mut = [1,1,3,3,3,3,2,1,2,2,3];

%% Display average of all the direction selective cells, also the one mnot above chirp QI

DSI_thr = 0.3;
PValue_thr = 0.05;

above_thr_dsi_mut = chirps_data.DSI_mut > DSI_thr & chirps_data.DSp_mut < PValue_thr;
above_thr_dsi_wt = chirps_data.DSI_wt > DSI_thr & chirps_data.DSp_wt < PValue_thr; 

sel_chirps_mut = chirps_data.chirps_avg_mut(:,above_thr_dsi_mut);
sel_chirps_wt = chirps_data.chirps_avg_wt(:,above_thr_dsi_wt);


if isfile('chirps/chirp_waveform.mat')
    load('chirp_waveform.mat'); % Load waveform
else
    disp('There is no waveform saved as chirps\chirp_waveform.mat. You can reconstruct the waveform by running the function reconstructChirp.m')
    
end


figure()

subplot(4,1,[1 2 3]);
stdshade(sel_chirps_mut',0.3,'r')
hold on
stdshade(sel_chirps_wt',0.3,'k')
hold off
xlabel('frames')
ylabel('norm activity')
legend('','hom','','wt')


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


%% Average for only cells above the QI and DSI

mut_sel_chirp_idx = chirps_data.chirps_qi_mut > 0.45;
wt_sel_chirp_idx = chirps_data.chirps_qi_wt > 0.45;

% DSI onlyt for neurons above threshold for chirps
DSI_mut_chirp_sel = chirps_data.DSI_mut(mut_sel_chirp_idx);
DSI_wt_chirp_sel = chirps_data.DSI_wt(wt_sel_chirp_idx);
DSP_mut_chirp_sel = chirps_data.DSp_mut(mut_sel_chirp_idx);
DSP_wt_chirp_sel = chirps_data.DSp_wt(wt_sel_chirp_idx);

% Idx of DS cells
above_thr_dsi_mut_chirp_sel = DSI_mut_chirp_sel > DSI_thr & DSP_mut_chirp_sel < PValue_thr;
above_thr_dsi_wt_chirp_sel = DSI_wt_chirp_sel > DSI_thr & DSP_wt_chirp_sel < PValue_thr; 

sel_chirps_mut_sig = chirps_data.chirps_avg_mut(:,mut_sel_chirp_idx);
sel_chirps_wt_sig = chirps_data.chirps_avg_wt(:,wt_sel_chirp_idx);

sel_chirps_mut_sig_DS = sel_chirps_mut_sig(:,above_thr_dsi_mut_chirp_sel);
sel_chirps_wt_sig_DS = sel_chirps_wt_sig(:,above_thr_dsi_wt_chirp_sel);

figure()

subplot(4,1,[1 2 3]);
stdshade(sel_chirps_mut_sig_DS',0.3,'r')
hold on
stdshade(sel_chirps_wt_sig_DS',0.3,'k')
hold off
xlabel('frames')
ylabel('norm activity')
legend('','hom','','wt')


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


%% same but not normalised

sel_chirps_mut_nn = chirps_data.not_norm_hom(:,:,mut_sel_chirp_idx);
sel_chirps_wt_nn = chirps_data.not_norm_wt(:,:,wt_sel_chirp_idx);

sel_chirps_mut_nn_DS = sel_chirps_mut_nn(:,:,above_thr_dsi_mut_chirp_sel);
sel_chirps_wt_nn_DS = sel_chirps_wt_nn(:,:,above_thr_dsi_wt_chirp_sel);

nn_mut_avg = squeeze(mean(sel_chirps_mut_nn_DS,2));
nn_wt_avg = squeeze(mean(sel_chirps_wt_nn_DS,2));

figure()

subplot(4,1,[1 2 3]);
stdshade(nn_mut_avg',0.3,'r')
hold on
stdshade(nn_wt_avg',0.3,'k')
hold off
xlabel('frames')
ylabel('dF/F')
legend('','hom','','wt')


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


%% Not normalised version first frames

N_frames = 80; % 10HZ, 8 s (b,w,b,g stim)

crop_nn_wt = nn_wt_avg(1:N_frames,:);
crop_nn_mut = nn_mut_avg(1:N_frames,:);

figure()

subplot(4,1,[1 2 3]);
stdshade(crop_nn_mut',0.3,'r')
hold on
stdshade(crop_nn_wt',0.3,'k')
hold off
xlabel('frames')
ylabel('dF/F')
legend('','hom','','wt')


% Customize axes
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

subplot(4,1,[4]);
plot(chirp_waveform(1:N_frames*10), 'LineWidth',1.5)

% Customize axes
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';

%% Peak quantifications for cropped stim version
% quantification of peaks: 90 pctl in response win - median in baseline win
baseline_win = [1,18];
resp1_win = [20,40];
baseline_win2 = [50,59];
resp2_win = [60,80];

% wt 
baseline_wt = median(crop_nn_wt(baseline_win(1):baseline_win(2),:),1);
baseline_wt_2 = median(crop_nn_wt(baseline_win2(1):baseline_win2(2),:),1);
resp1_wt = prctile(crop_nn_wt(resp1_win(1):resp1_win(2),:),95,1);
resp2_wt = prctile(crop_nn_wt(resp2_win(1):resp2_win(2),:),95,1);

% peaks
peak1_wt = resp1_wt;% - baseline_wt;
peak2_wt = resp2_wt; %- baseline_wt_2;

% UNCOMMENT TO TEST
n_examples = 6;                       % number of ROIs to show
roi_idx = randperm(size(crop_nn_wt,2), n_examples);

figure; clf
t = 1:size(crop_nn_wt,1);

for i = 1:n_examples
    subplot(2,3,i); hold on
    
    roi = roi_idx(i);
    trace = crop_nn_wt(:, roi);
    
    % plot trace
    plot(t, trace, 'k', 'LineWidth', 1.2)
    
    % shade windows
    ylims = ylim;
    patch([baseline_win fliplr(baseline_win)], ...
          [ylims(1) ylims(1) ylims(2) ylims(2)], ...
          [0.8 0.8 0.8], 'FaceAlpha', 0.2, 'EdgeColor', 'none')
      
    patch([resp1_win fliplr(resp1_win)], ...
          [ylims(1) ylims(1) ylims(2) ylims(2)], ...
          [1 0.6 0.6], 'FaceAlpha', 0.2, 'EdgeColor', 'none')
    
    patch([baseline_win2 fliplr(baseline_win2)], ...
          [ylims(1) ylims(1) ylims(2) ylims(2)], ...
          [0.8 0.8 0.8], 'FaceAlpha', 0.2, 'EdgeColor', 'none')  
      
    patch([resp2_win fliplr(resp2_win)], ...
          [ylims(1) ylims(1) ylims(2) ylims(2)], ...
          [0.6 0.6 1], 'FaceAlpha', 0.2, 'EdgeColor', 'none')
    
    % overlay extracted values
    plot(resp1_win, [resp1_wt(roi) resp1_wt(roi)], 'r--', 'LineWidth', 1)
    plot(resp2_win, [resp2_wt(roi) resp2_wt(roi)], 'b--', 'LineWidth', 1)
    plot(baseline_win, [baseline_wt(roi) baseline_wt(roi)], 'k--')
    plot(baseline_win2, [baseline_wt_2(roi) baseline_wt_2(roi)], 'g--')
    
    title(sprintf('ROI %d', roi))
    xlabel('Frames')
    ylabel('\DeltaF/F')
    box off
end

sgtitle('WT example traces with baseline and percentile peaks')


% mut 
baseline_mut = median(crop_nn_mut(baseline_win(1):baseline_win(2),:),1);
baseline_mut_2 = median(crop_nn_mut(baseline_win2(1):baseline_win2(2),:),1);
resp1_mut = prctile(crop_nn_mut(resp1_win(1):resp1_win(2),:),95,1);
resp2_mut = prctile(crop_nn_mut(resp2_win(1):resp2_win(2),:),95,1);

% peaks
peak1_mut = resp1_mut;% - baseline_mut;
peak2_mut = resp2_mut;% - baseline_mut_2;

% figure
figure; clf

% ---------- Peak 1 ----------
subplot(1,2,1); hold on

% overlay points (retinas) with jitter
scatter(1 + 0.08*randn(size(peak1_wt)),  peak1_wt,  40, 'k', 'filled')
scatter(2 + 0.08*randn(size(peak1_mut)), peak1_mut, 40, 'r', 'filled')



xlim([0.5 2.5]); set(gca,'XTick',[1 2],'XTickLabel',{'WT','hom'})
ylabel('Peak 1 = P95(resp1) - median(base1)')
title('Peak 1 (per retina)')
box off

% ---------- Peak 2 ----------
subplot(1,2,2); hold on

scatter(1 + 0.08*randn(size(peak2_wt)),  peak2_wt,  40, 'k', 'filled')
scatter(2 + 0.08*randn(size(peak2_mut)), peak2_mut, 40, 'r', 'filled')



xlim([0.5 2.5]); set(gca,'XTick',[1 2],'XTickLabel',{'WT','hom'})
ylabel('Peak 2 = P95(resp2) - median(base2)')
title('Peak 2 (per retina)')
box off

sgtitle('Peak amplitudes (violin + retina points)')

%% Per retina plot 
% Uses your existing DS+QI-selected matrices:
%   ssel_chirps_mut_sig_DS (frames x nSelHomcells)
% and your "FOV count per retina" vectors:
%   wt_id_retina, wt_id_mut

% Map retina FOV
retina_of_fov_wt  = repelem(1:numel(wt_id_retina), wt_id_retina); % length = nFOV_wt
retina_of_fov_mut = repelem(1:numel(wt_id_mut),    wt_id_mut);    % length = nFOV_mut

% cell retina mapping
retina_id_per_cell_wt = retina_of_fov_wt(chirps_data.idxs_FOV_wt);
retina_id_per_cell_mut = retina_of_fov_mut(chirps_data.idxs_FOV_mut);


wt_qi_idx_all  = find(wt_sel_chirp_idx);     % full WT cell indices that passed QI
mut_qi_idx_all = find(mut_sel_chirp_idx);    % full hom cell indices that passed QI
wt_sel_cells_allIdx  = wt_qi_idx_all(  above_thr_dsi_wt_chirp_sel  );  % full WT indices for DS+QI
mut_sel_cells_allIdx = mut_qi_idx_all( above_thr_dsi_mut_chirp_sel );  % full hom indices for DS+QI
% 
% Retina ID per selected cell (matches columns of sel_chirps_*_sig_DS)
retID_wt  = retina_id_per_cell_wt(  wt_sel_cells_allIdx  );
retID_mut = retina_id_per_cell_mut( mut_sel_cells_allIdx );
% el_chirps_wt_sig_DS  (frames x nSelWTcells)
%   

%% Per-retina peak averages plot

% width of the median bar
w = 0.18;

% --- compute per-retina mean (and optionally SEM) ---
uR_wt  = unique(retID_wt);
uR_mut = unique(retID_mut);

peak1_wt_retMean  = nan(size(uR_wt));
peak2_wt_retMean  = nan(size(uR_wt));
nCells_wt_ret     = zeros(size(uR_wt));

for i = 1:numel(uR_wt)
    idx = (retID_wt == uR_wt(i));
    nCells_wt_ret(i)    = sum(idx);
    peak1_wt_retMean(i) = mean(peak1_wt(idx), 'omitnan');
    peak2_wt_retMean(i) = mean(peak2_wt(idx), 'omitnan');
 
end

peak1_mut_retMean = nan(size(uR_mut));
peak2_mut_retMean = nan(size(uR_mut));
nCells_mut_ret    = zeros(size(uR_mut));

for i = 1:numel(uR_mut)
    idx = (retID_mut == uR_mut(i));
    nCells_mut_ret(i)    = sum(idx);
    peak1_mut_retMean(i) = mean(peak1_mut(idx), 'omitnan');
    peak2_mut_retMean(i) = mean(peak2_mut(idx), 'omitnan');
end

% Plot per-retina means (points = retinas)
figure('Color','w','Position',[200 200 900 600]); 

% ---------- Peak 1 ----------
subplot(1,2,1); hold on
scatter(1 + 0.06*randn(size(peak1_wt_retMean)),  peak1_wt_retMean, 60, 'k', 'filled')
scatter(2 + 0.06*randn(size(peak1_mut_retMean)), peak1_mut_retMean, 60, 'r', 'filled')

% group mean ± SEM across RETINAS (not cells)
m_wt  = mean(peak1_wt_retMean, 'omitnan');  
m_mut = mean(peak1_mut_retMean,'omitnan');  
plot([1-w 1+w], [m_wt m_wt], 'k', 'LineWidth', 3)
plot([2-w 2+w], [m_mut m_mut], 'r', 'LineWidth', 3)

xlim([0.5 2.5]); set(gca,'XTick',[1 2],'XTickLabel',{'WT','hom'})
ylabel('Peak 1 (per retina mean across cells)')
title(sprintf('Peak 1 (WT retinas=%d, hom retinas=%d)', numel(uR_wt), numel(uR_mut)))
box off

% Customize axes
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';

% ---------- Peak 2 ----------
subplot(1,2,2); hold on
scatter(1 + 0.06*randn(size(peak2_wt_retMean)),  peak2_wt_retMean, 60, 'k', 'filled')
scatter(2 + 0.06*randn(size(peak2_mut_retMean)), peak2_mut_retMean, 60, 'r', 'filled')

m_wt  = mean(peak2_wt_retMean, 'omitnan');  
m_mut = mean(peak2_mut_retMean,'omitnan');  
plot([1-w 1+w], [m_wt m_wt], 'k', 'LineWidth', 3)
plot([2-w 2+w], [m_mut m_mut], 'r', 'LineWidth', 3)

xlim([0.5 2.5]); set(gca,'XTick',[1 2],'XTickLabel',{'WT','hom'})
ylabel('Peak 2 (per retina mean across cells)')
title(sprintf('Peak 2 (WT retinas=%d, hom retinas=%d)', numel(uR_wt), numel(uR_mut)))
box off

sgtitle('Peak amplitudes averaged per retina')

% Customize axes
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';


% Statistics
p_peak1 = ranksum(peak1_wt_retMean,peak1_mut_retMean);
p_peak2 = ranksum(peak2_wt_retMean,peak2_mut_retMean);

%%
% need to select for dsi and for chirp qi
group_idx_sel_mut = chirps_data.group_idx_hom(above_thr_dsi_mut_chirp_sel);
group_idx_sel_wt = chirps_data.group_idx_wt(above_thr_dsi_wt_chirp_sel);

% random permutation of indexes
nNeu_mut = size(sel_chirps_mut_sig_DS,2);
nNeu_wt = size(sel_chirps_wt_sig_DS,2);
min_neu = 150;

idx_rnd_wt = randperm(nNeu_wt,min_neu);
idx_rnd_mut = randperm(nNeu_mut,min_neu);

% wt
display_cluster_activity(group_idx_sel_wt(idx_rnd_wt),sel_chirps_wt_sig_DS(:,idx_rnd_wt)')

% mut
display_cluster_activity(group_idx_sel_mut(idx_rnd_mut),sel_chirps_mut_sig_DS(:,idx_rnd_mut)')


%% Auxiliary function

function display_cluster_activity(group_idx,chirps)
% function to display activity of cells in chirp analysis ordered by
% clusters

    % 1. Sort cells by group index
    [sorted_groups, sort_idx] = sort(group_idx);
    chirps_sorted = chirps(sort_idx, :);
    
    % 2. Plot using imagesc
    figure('Position', [200,300, 600,500]);
    imagesc(chirps_sorted);
%     colormap('redblue'); 
    colormap(flipud(othercolor("RdBu11")));
    colorbar;
    xlabel('Time');
    ylabel('Cells ');
    title('Chirps activity ordered');
    ax=gca;
    ax.FontSize = 15;
    ax.Box = 'off';
    ax.LineWidth = 2;   
    
    % 3. Add colored patch or bar to indicate cluster group on the side
    % Generate a color for each group
    unique_groups = unique(sorted_groups);
    n_groups = numel(unique_groups);
    group_colors = lines(n_groups); 

    
    % Create a color bar representing group identity
    hold on;
    ax1 = gca;
    ax1_pos = ax1.Position;
    
    % Create small axes for group color bar
    ax2 = axes('Position', [ax1_pos(1) - 0.08, ax1_pos(2), 0.05, ax1_pos(4)]);
    imagesc(sorted_groups);
    colormap(ax2, group_colors);
    set(ax2, 'YTick', [], 'XTick', []);
    ylabel(ax2, 'Group');
  

    
    % Add group separator lines
    hold(ax1, 'on');
    for i = 2:n_groups
        idx = find(sorted_groups == unique_groups(i), 1, 'first');
        yline(ax1, idx - 0.5, 'k--', 'LineWidth', 1);

    hold(ax2, 'on');
    for i = 2:n_groups
        idx = find(sorted_groups == unique_groups(i), 1, 'first');
        yline(ax2, idx - 0.5, 'k', 'LineWidth', 1);
    end
    end

end





