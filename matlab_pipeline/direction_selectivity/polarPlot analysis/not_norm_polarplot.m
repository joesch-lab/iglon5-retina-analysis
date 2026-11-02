%% Display average polar plot of ds cells without normalizing responses

clear;

path_dsi_hom = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/dsi/grouped_data/all_dsi_IGLON5_hom.mat';
path_dsi_wt = '<DATA_ROOT>/thy1jrgeco8.5/dsi/grouped_data/dsi_Thy1_jrgeco8_5_wt.mat';

path_ds_hom = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/ds/grouped_data/all_ds_IGLON5_hom.mat';
path_ds_wt = '<DATA_ROOT>/thy1jrgeco8.5/ds/grouped_data/ds_thy1jrgeco8_5_ctr.mat';

threshold_dsi = 0.3; 
threshold_dsp = 0.05;

% load data
dsi_hom = load(path_dsi_hom).data;
dsi_wt = load(path_dsi_wt).data;

ds_hom = load(path_ds_hom).data;
ds_wt = load(path_ds_wt).data;


clearvars -except dsi_hom dsi_wt  ds_hom ds_wt 


%% Get not normalized traces and indexes of p-values selected neurons

angles = dsi_wt(1).angles(1,:);

[ds_avg_wt, PDs_wt, theta_wt, DSIs_wt, ds_data_wt]  = get_avg_ds_bar_response(ds_wt,dsi_wt, 'ds_sig');
[ds_avg_hom, PDs_hom, theta_hom, DSIs_hom, ds_data_hom]  = get_avg_ds_bar_response(ds_hom,dsi_hom, 'ds_sig');


al_wt = get_aligned_responses(ds_avg_wt,PDs_wt, angles);
al_hom = get_aligned_responses(ds_avg_hom,PDs_hom, angles);


mean_wt = mean(al_wt);
std_wt = std(al_wt);
mean_mut = mean(al_hom);
std_mut = std(al_hom);


% plot as a polar plot
figure();
polarplot([angles angles(1)], [mean_wt mean_wt(1)], "Color",'k', 'LineWidth',2)
hold on
polarplot([angles angles(1)], [mean_mut mean_mut(1)], "Color",'r', 'LineWidth',2)
hold off
title('Aligned mean polarplot for all directions')
Ax = gca;
Ax.RTickLabel = [];
Ax.ThetaTickLabel = [];


% plot as a stdshade plot
figure();
stdshade(al_wt, 0.3,'k')
hold on 
stdshade(al_hom,0.3,'r')
hold off
title("Aligned mean response  not normalized with SEM")
xlabel('directon')
ylabel('response')

% show it as a box-plot with statistical quantification (Mann–Whitney U
% test)
pvals_hom_wt = [];
pvals_het_hom = [];

for ii = 1:8
    
    p1 = ranksum(al_wt(:,ii), al_hom(:,ii));
    p2 = ranksum(al_wt(:,ii), al_het(:,ii));
    
    pvals_hom_wt = [pvals_hom_wt; p1];
    pvals_het_hom = [pvals_het_hom; p3];

end


%% Display activity of a neuorn form hom and wt with similar DSI - example trace

% Neuron indices to use
ii_wt = 145;
%ii_hom = 28;
ii_hom = 237;

% Preferred directions 
PD_ii_wt = rad2deg(PDs_wt(ii_wt));
PD_ii_hom = rad2deg(PDs_hom(ii_hom));

% Stimulus directions in degrees (adjust if yours differ)
angles = linspace(0, 315, 8); % 8 directions from 0 to 315 by 45 deg

% Find indices of PDs closest to each neuron's PD
[~, PD_idx_wt] = min(abs(angles - PD_ii_wt));
[~, PD_idx_hom] = min(abs(angles - PD_ii_hom));

% Extract neuron data: reps x directions x frames
neuron_wt = squeeze(ds_data_wt(ii_wt, :, :, :)); 
neuron_hom = squeeze(ds_data_hom(ii_hom, :, :, :));

num_reps_wt = size(neuron_wt, 1);
num_reps_hom = size(neuron_hom, 1);
num_dirs = size(neuron_wt, 2);
num_frames = size(neuron_wt, 3);

gap = 20; % frames gap between directions
total_length = num_dirs * num_frames + (num_dirs - 1) * gap;
x = 1:total_length;

% Circularly shift directions to center PD in the middle
center_pos = ceil(num_dirs/2);

shift_wt = mod(center_pos - PD_idx_wt, num_dirs);
shift_hom = mod(center_pos - PD_idx_hom, num_dirs);

neuron_wt = circshift(neuron_wt, [0, shift_wt, 0]);  % shift directions dimension
neuron_hom = circshift(neuron_hom, [0, shift_hom, 0]);

% Initialize response matrices with NaNs
responses_wt = nan(num_reps_wt, total_length);
responses_hom = nan(num_reps_hom, total_length);

% Fill wt responses with gaps
for dir = 1:num_dirs
    start_idx = (dir-1)*(num_frames + gap) + 1;
    end_idx = start_idx + num_frames - 1;
    for rep = 1:num_reps_wt
        responses_wt(rep, start_idx:end_idx) = squeeze(neuron_wt(rep, dir, :));
    end
end

% Fill hom responses with gaps
for dir = 1:num_dirs
    start_idx = (dir-1)*(num_frames + gap) + 1;
    end_idx = start_idx + num_frames - 1;
    for rep = 1:num_reps_hom
        responses_hom(rep, start_idx:end_idx) = squeeze(neuron_hom(rep, dir, :));
    end
end

% Compute mean responses across repetitions
mean_wt = nanmean(responses_wt, 1);
mean_hom = nanmean(responses_hom, 1);

fr = 10; % frame rate Hz
time_sec = x / fr;

% Plot
figure; 
tiledlayout('flow')

ax1 = nexttile;
% WT single reps: black semi-transparent (use alpha for transparency)
for rep = 1:num_reps_wt
    p = plot(time_sec, responses_wt(rep, :), 'k');
    p.Color(4) = 0.2; % set alpha transparency
    hold on;
end
% Plot averages (solid lines)
plot(time_sec, mean_wt, 'k-', 'LineWidth', 2);

% Vertical lines for direction boundaries
for dir = 1:(num_dirs-1)
    boundary = dir * (num_frames + gap) - gap/2;
    xline(boundary/fr, '--k');
end
hold off
ylim([-5 20])

ax1.FontSize = 15;
ax1.Box = 'off';
ax1.LineWidth = 2;

xlabel('Time (s)');
ylabel('Response (dF/F)');
title(sprintf('Neuron %d, DSI: %.2f ', ii_wt, DSIs_wt(ii_wt)));

ax2 = nexttile;
% HOM single reps: red semi-transparent
for rep = 1:num_reps_hom
    p = plot(time_sec, responses_hom(rep, :), 'r');
    p.Color(4) = 0.3;
    hold on
end
plot(time_sec, mean_hom, 'r-', 'LineWidth', 2);

% Vertical lines for direction boundaries
for dir = 1:(num_dirs-1)
    boundary = dir * (num_frames + gap) - gap/2;
    xline(boundary/fr, '--k');
end
hold off
ylim([-5 20])

ax2.FontSize = 15;
ax2.Box = 'off';
ax2.LineWidth = 2;

xlabel('Time (s)');
ylabel('Response (dF/F)');
title(sprintf('Neuron %d, DSI: %.2f ', ii_hom, DSIs_hom(ii_hom)));

%% Add polar plot for the example cells

% get average polar plot
mean_wt_dir = squeeze(mean(neuron_wt, 1)); % directions × frames
mean_hom_dir = squeeze(mean(neuron_hom, 1));
% Average across frames 
mean_wt_dir = mean(mean_wt_dir, 2); % directions
mean_hom_dir = mean(mean_hom_dir, 2);
% Duplicate first value 
mean_wt_dir = [mean_wt_dir; mean_wt_dir(1)];
mean_hom_dir = [mean_hom_dir; mean_hom_dir(1)];

angles_rad = deg2rad(angles);
angles_rad = [angles_rad angles_rad(1)];

% color for mut plot
hex = '#900000';
rgb = sscanf(hex(2:end),'%2x%2x%2x',[1 3])/255;  % [0-1] scale

% wt figure
figure;
ax1 = polaraxes;   % create polar axes
hold(ax1, 'on');
for rep = 1:num_reps_wt
    rep_avg = mean(neuron_wt(rep, :, :), 3);  % average across frames
    rep_avg = [rep_avg(:); rep_avg(1)];       % close the circle
    polarplot(ax1, angles_rad, rep_avg, 'k', 'LineWidth', 2, 'Color', [0 0 0 0.2]);
end
polarplot(ax1, angles_rad, mean_wt_dir, 'k-', 'LineWidth', 4);
title(ax1, sprintf('WT neuron %d', ii_wt));
rlim(ax1, [0 3]); 
ax1.ThetaTick = []; 
ax1.FontSize = 20;

% hom figure
figure;
ax2 = polaraxes;
hold(ax2, 'on');
for rep = 1:num_reps_hom
    rep_avg = mean(neuron_hom(rep, :, :), 3);
    rep_avg = [rep_avg(:); rep_avg(1)];
    polarplot(ax2, angles_rad, rep_avg, 'r', 'LineWidth', 2, 'Color',[rgb 0.3]);
end
polarplot(ax2, angles_rad, mean_hom_dir, '-', 'LineWidth', 4, 'Color','#900000');
title(ax2, sprintf('HOM neuron %d', ii_hom));
rlim(ax2, [0 3]); 
ax2.ThetaTick = []; 
ax2.FontSize = 20; 



 %% Display as violin plot values of PD and N


figure;
hold on;

% Get the number of directions (assuming columns represent directions)
num_dirs = size(al_wt, 2); 

% Create violin plots with adjusted x positions
vp_wt = violinplot(al_wt, 1:num_dirs, 'ViolinColor', [0 0 0],'ViolinAlpha', 0.5, 'ShowData', true); % WT at original positions
vp_hom = violinplot(al_hom, 1:num_dirs, 'ViolinColor', [144, 0, 0] / 255, 'ViolinAlpha', 0.5, 'ShowData', true); % MUT slightly shifted

jitter_strength = 0.15; % make this big enough to see!

for i = 1:num_dirs
    
    vp_hom(i).ViolinPlot.XData = vp_hom(i).ViolinPlot.XData + 0.2; % Shift the density plot
    vp_hom(i).BoxPlot.XData = vp_hom(i).BoxPlot.XData + 0.2;       % Shift box plot
    vp_hom(i).ScatterPlot.SizeData = 10;
    vp_hom(i).ScatterPlot.XData = vp_hom(i).ScatterPlot.XData + 0.2; % Shift data points
    vp_hom(i).MedianPlot.XData = vp_hom(i).MedianPlot.XData + 0.2;  % Shift median line
    
    vp_wt(i).ViolinPlot.XData = vp_wt(i).ViolinPlot.XData - 0.2; % Shift the density plot
    vp_wt(i).BoxPlot.XData = vp_wt(i).BoxPlot.XData - 0.2;       % Shift box plot
    vp_wt(i).ScatterPlot.SizeData = 10;
    vp_wt(i).ScatterPlot.XData = vp_wt(i).ScatterPlot.XData - 0.2; % Shift data points
    vp_wt(i).MedianPlot.XData = vp_wt(i).MedianPlot.XData - 0.2; 

end

% Formatting
ax = gca; % Get current axes
ylim(ax, [0, 5]);
xlabel('Directions');
ylabel('Mean dF/F');
title('WT vs HOM');

hold off;
ax=gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;


%% Mann–Whitney (ranksum) for directions 1,3,5,7 + Bonferroni correction

dirs_test = [1 3 5 7];                 % PD, +90, ND, -90 (with your alignment)
n_tests   = numel(dirs_test);

p_raw  = nan(1, n_tests);
p_bonf = nan(1, n_tests);
Ustat  = nan(1, n_tests);              % ranksum "stats.ranksum" (MATLAB's U-like statistic)

for k = 1:n_tests
    d = dirs_test(k);

    x = al_wt(:, d);
    y = al_hom(:, d);

    % Remove NaNs just in case
    x = x(isfinite(x));
    y = y(isfinite(y));

    [p, ~, stats] = ranksum(x, y);     % Mann–Whitney U / Wilcoxon rank-sum
    p_raw(k) = p;
    Ustat(k) = stats.ranksum;
end

% Bonferroni correction
p_bonf = min(p_raw * n_tests, 1);

% Display results
T = table(dirs_test(:), p_raw(:), p_bonf(:), Ustat(:), ...
    'VariableNames', {'Direction', 'p_raw', 'p_bonf', 'ranksum_stat'});
disp('Mann–Whitney (WT vs HOM) for directions 1,3,5,7 (Bonferroni corrected):');
disp(T);

% OPTIONAL: add significance stars on the existing violin figure
hold on;

% choose y-positions above the data for each direction
ymax = max([al_wt(:,dirs_test); al_hom(:,dirs_test)], [], 'all', 'omitnan');
yr   = range([al_wt(:,dirs_test); al_hom(:,dirs_test)], 'all');
if yr == 0, yr = 1; end

for k = 1:n_tests
    d = dirs_test(k);

    % map p-value to stars (using Bonferroni-corrected p)
    pb = p_bonf(k);
    if pb < 1e-4
        stars = '****';
    elseif pb < 1e-3
        stars = '***';
    elseif pb < 1e-2
        stars = '**';
    elseif pb < 5e-2
        stars = '*';
    else
        stars = 'n.s.';
    end

    % bracket between WT (x=d-0.2) and HOM (x=d+0.2)
    x1 = d - 0.2;
    x2 = d + 0.2;

    % set a per-direction y-level so brackets don't overlap
    y  = ymax + (0.06 + 0.04*k) * yr;
    h  = 0.02 * yr;

    plot([x1 x1 x2 x2], [y y+h y+h y], 'k-', 'LineWidth', 1.5);
    text(mean([x1 x2]), y+h + 0.01*yr, stars, ...
        'HorizontalAlignment', 'center', 'FontSize', 16, 'FontWeight', 'bold');
end

hold off;




%% Plot DSI vs mean dF/F (WT vs HOM)

% Mean response per neuron (mean across directions)
mean_df_wt  = al_wt(:,1);
mean_df_hom = al_hom(:,1);

% Ensure column vectors
DSIs_wt  = DSIs_wt(:);
DSIs_hom = DSIs_hom(:);
mean_df_wt  = mean_df_wt(:);
mean_df_hom = mean_df_hom(:);

% Optional: remove NaNs/Infs
good_wt  = isfinite(DSIs_wt)  & isfinite(mean_df_wt);
good_hom = isfinite(DSIs_hom) & isfinite(mean_df_hom);

figure; hold on;

% Scatter
scatter(DSIs_wt(good_wt),   mean_df_wt(good_wt),   25, 'k', 'filled', 'MarkerFaceAlpha', 0.35);
scatter(DSIs_hom(good_hom), mean_df_hom(good_hom), 25, [144 0 0]/255, 'filled', 'MarkerFaceAlpha', 0.35);


% Fit + plot simple linear trend lines (optional but helpful)
p_wt  = polyfit(DSIs_wt(good_wt),   mean_df_wt(good_wt),   1);
p_hom = polyfit(DSIs_hom(good_hom), mean_df_hom(good_hom), 1);

xfit = linspace(0, 1, 200);
plot(xfit, polyval(p_wt,  xfit), 'k-', 'LineWidth', 2);
plot(xfit, polyval(p_hom, xfit), '-', 'Color', [144 0 0]/255, 'LineWidth', 2);

% Spearman correlation (robust to nonlinearity/outliers)
[r_wt,  pval_wt]  = corr(DSIs_wt(good_wt),   mean_df_wt(good_wt),   'Type', 'Spearman');
[r_hom, pval_hom] = corr(DSIs_hom(good_hom), mean_df_hom(good_hom), 'Type', 'Spearman');

xlabel('DSI');
ylabel('Mean dF/F (PD direction)');
legend({'WT', 'HOM', 'WT fit', 'HOM fit'}, 'Location', 'best');
title(sprintf('DSI vs mean dF/F | WT Spearman r=%.2f (p=%.2g), HOM r=%.2f (p=%.2g)', ...
    r_wt, pval_wt, r_hom, pval_hom));

ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;
xlim([0 1]);  % DSI typically in [0,1]
hold off;






%% TEST: P sig neurons, below 0.2 DSI

angles = dsi_wt(1).angles(1,:);

[ds_avg_wt_psig, PDs_wt_psig, theta_wt_psig, DSIs_wt_psig]  = get_avg_ds_bar_response(ds_wt,dsi_wt, 'dsp_sig');
[ds_avg_hom_psig, PDs_hom_psig, theta_hom_psig, DSIs_hom_psig]  = get_avg_ds_bar_response(ds_hom,dsi_hom, 'dsp_sig');

al_wt_psig = get_aligned_responses(ds_avg_wt_psig,PDs_wt_psig, angles);
al_hom_psig = get_aligned_responses(ds_avg_hom_psig,PDs_hom_psig, angles);
% 
% figure();
% stdshade(al_wt_psig, 0.3,'k')
% hold on 
% stdshade(al_hom_psig,0.3,'r')
% hold off
% title("Aligned mean response  not normalized with SEM - less pVal< 0.05, DSI< 0.25")
% xlabel('directon')
% ylabel('response')


% Displat PD - increase in response:
PD_resp_wt_psig = al_wt_psig(:,1);
PD_resp_hom_psig = al_hom_psig(:,1);
PD_al_wt = al_wt(:,1);
PD_al_hom = al_hom(:,1);

% Combine data into a single matrix for plotting
data = [PD_resp_wt_psig; PD_resp_hom_psig; PD_al_wt; PD_al_hom];
order = {'wt DS','hom DS','wt not DS','hom not DS'};

% Create group labels
groups = [repmat({'wt not DS'}, size(PD_resp_wt_psig)); 
          repmat({'hom not DS'}, size(PD_resp_hom_psig)); 
          repmat({'wt DS'}, size(PD_al_wt)); 
          repmat({'hom DS'}, size(PD_al_hom))];

figure;
violins = violinplot(data, groups, 'GroupOrder', order);

% Assign colors manually
violins(1,1).ViolinColor = {[0,0,0]}; 
violins(1,2).ViolinColor = {[144 0 0] / 255}; 
violins(1,3).ViolinColor = {[0,0,0]}; 
violins(1,4).ViolinColor = {[144 0 0] / 255}; 


ax = gca; % Get current axes
ylim(ax, [0, 5]);
ylabel('dF/F');
%title('PD Responses in DS cells and not DS cells');
ax.FontSize = 15;
ax.Box = 'off';
ax.LineWidth = 2;


% Plot a line connecting the averages
hold on;
plot([1, 2], [median(PD_al_wt), median(PD_al_hom)], '-o', 'Color', 'k', 'LineWidth', 2, 'MarkerSize', 8);
plot([3, 4], [median(PD_resp_wt_psig), median(PD_resp_hom_psig)], '-o', 'Color', 'k', 'LineWidth', 2, 'MarkerSize', 8);
hold off;

% Ranksum tests

% DS cells (WT vs HOM)
[p_ds, h_ds] = ranksum(PD_al_wt, PD_al_hom);

% non-DS cells (WT vs HOM)
[p_nonds, h_nonds] = ranksum(PD_resp_wt_psig, PD_resp_hom_psig);

p_ds_corr    = min(p_ds * 2, 1);
p_nonds_corr = min(p_nonds * 2, 1);


% Display results
disp(['Ranksum p-value DS cells: ', num2str(p_ds_corr)]);
disp(['Ranksum p-value non-DS cells: ', num2str(p_nonds_corr)]);


%% Violin plot of PD and ND

% 
ND_al_wt = al_wt(:,5);
ND_al_hom = al_hom(:,5);

% Combine data into a single matrix for plotting
data2 = [PD_al_wt; ND_al_wt; PD_al_hom; ND_al_hom];

% Create group labels
groups2 = [repmat({'PD wt'}, size(PD_al_wt)); 
          repmat({'ND wt'}, size(ND_al_wt)); 
          repmat({'PD hom'}, size(PD_al_hom)); 
          repmat({'ND hom'}, size(ND_al_hom))];

% Specify the group order manually
groupOrder = {'PD wt', 'ND wt', 'PD hom', 'ND hom'};

viol2 = violinplot(data2, groups2, 'GroupOrder',groupOrder);

% Assign colors manually
viol2(1,1).ViolinColor = {[0, 0, 0]}; 
viol2(1,2).ViolinColor = {[0, 0, 0]}; 
viol2(1,3).ViolinColor = { [144 0 0] / 255}; 
viol2(1,4).ViolinColor = {[144 0 0] / 255}; 


ax = gca; % Get current axes
ylim(ax, [0, 5]);
xlabel('Groups');
ylabel('dF/F');
title('PD Responses in DS cells and not DS cells');
grid on;


% Plot a line connecting the averages
hold on;
plot([1, 2], [median(PD_al_wt), median(ND_al_wt)], '-o', 'Color', 'k', 'LineWidth', 2, 'MarkerSize', 8);
plot([3, 4], [median(PD_al_hom), median(ND_al_hom)], '-o', 'Color', 'k', 'LineWidth', 2, 'MarkerSize', 8);
hold off;






%% Slectivity vs gain all dir (mean response)

figure; hold on;

wt_ref = prctile(avg_resp_wt, 95);

avg_wt = avg_resp_wt./wt_ref;
avg_hom = avg_resp_hom./wt_ref;

% WT
scatter(avg_wt, pdnd_wt, ...
    25, 'k', 'filled', ...
    'MarkerFaceAlpha', 0.25, ...
    'MarkerEdgeAlpha', 0.25);

% HOM
scatter(avg_hom, pdnd_hom, ...
    25, [144 0 0]/255, 'filled', ...
    'MarkerFaceAlpha', 0.25, ...
    'MarkerEdgeAlpha', 0.25);

% ---- WT mean and SD ----
mu_wt_avg = mean(avg_wt);
mu_wt_pdnd = mean(pdnd_wt);
sd_wt_avg = std(avg_wt);
sd_wt_pdnd = std(pdnd_wt);

% Plot WT mean point
plot(mu_wt_avg, mu_wt_pdnd, 'ko', 'MarkerFaceColor','k', 'MarkerSize',8);

% WT horizontal SD bar 
plot([mu_wt_avg - sd_wt_avg, mu_wt_avg + sd_wt_avg], ...
     [mu_wt_pdnd,              mu_wt_pdnd], ...
     'k-', 'LineWidth', 2);

% WT vertical SD bar 
plot([mu_wt_avg, mu_wt_avg], ...
     [mu_wt_pdnd - sd_wt_pdnd, mu_wt_pdnd + sd_wt_pdnd], ...
     'k-', 'LineWidth', 2);

% ---- HOM mean and SD ----
mu_hom_avg = mean(avg_hom);
mu_hom_pdnd = mean(pdnd_hom);
sd_hom_avg = std(avg_hom);
sd_hom_pdnd = std(pdnd_hom);

% Plot HOM mean point
plot(mu_hom_avg, mu_hom_pdnd, 'o', 'Color',[144 0 0]/255, ...
     'MarkerFaceColor',[144 0 0]/255, 'MarkerSize',8);

% HOM horizontal SD bar (ND direction)
plot([mu_hom_avg - sd_hom_avg, mu_hom_avg + sd_hom_avg], ...
     [mu_hom_pdnd,               mu_hom_pdnd], ...
     'Color',[144 0 0]/255, 'LineWidth', 2);

% HOM vertical SD bar (PD direction)
plot([mu_hom_avg, mu_hom_avg], ...
     [mu_hom_pdnd - sd_hom_pdnd, mu_hom_pdnd + sd_hom_pdnd], ...
     'Color',[144 0 0]/255, 'LineWidth', 2);


%plot([0 1], [0 1], 'k--', 'LineWidth', 2);

xlabel('average response');
ylabel('(PD - ND) / (PD + ND)');
%xlim([0,3]);
%legend({'WT','HOM','No selectivity'}, 'Location','best');

ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

title('Selectivity vs gain all dir');

hold off;

% STAT:
% % WT correlation
% [r_wt, p_wt] = corr(avg_resp_wt, pdnd_wt, 'Type','Pearson');
% 
% % HOM correlation
% [r_hom, p_hom] = corr(avg_resp_hom, pdnd_hom, 'Type','Pearson');
% 
% fprintf('WT: r = %.3f, p = %.4f\n', r_wt, p_wt);
% fprintf('HOM: r = %.3f, p = %.4f\n', r_hom, p_hom);
% 
% % Combine
% avg_all  = [avg_resp_wt; avg_resp_hom];
% dsi_all  = [pdnd_wt; pdnd_hom];
% 
% % Genotype coding (0 = WT, 1 = HOM)
% geno = [zeros(length(avg_resp_wt),1);
%         ones(length(avg_resp_hom),1)];
% 
% tbl = table(avg_all, dsi_all, geno, ...
%     'VariableNames', {'Response','DSI','Genotype'});
% 
% lm = fitlm(tbl, 'DSI ~ Response * Genotype');
% 
% disp(lm)




%% MIxed effect MODEL

% Which retina each FOV belongs to: wt_id_retina(i) = retina ID for FOV i.
% E.g. FOV 1 and 2 → retina 1, FOV 3 → retina 2, FOV 4,5,6 → retina 2,3,4, ...
wt_id_retina = [1,1,2,2,2,3,4,4,4,5,5,5,6,6,7];
wt_id_mut = [1,2,3,3,3,4,4,4,5,5,5,6,6,6,7,7,8,9,9,10,10,11,11,11];

assert(numel(wt_id_retina) == numel(dsi_wt), ...
    'wt_id_retina must have one entry per WT FOV (numel(dsi_wt) = %d).', numel(dsi_wt));
assert(numel(wt_id_mut) == numel(dsi_hom), ...
    'wt_id_mut must have one entry per HOM FOV (numel(dsi_hom) = %d).', numel(dsi_hom));

% number of DS cells per FOV (same selection as get_avg_ds_bar_response with 'ds_sig')
n_cells_wt_per_fov  = arrayfun(@(ii) numel(dsi_wt(ii).idx_above_thr),  (1:numel(dsi_wt))');
n_cells_hom_per_fov = arrayfun(@(ii) numel(dsi_hom(ii).idx_above_thr), (1:numel(dsi_hom))');

% per-cell retina ID: cells from FOV i get retina wt_id_retina(i)
retina_id_wt  = repelem(wt_id_retina(:),  n_cells_wt_per_fov);
retina_id_hom = repelem(wt_id_mut(:),    n_cells_hom_per_fov);

% unique retina per genotype so WT retina 1 and HOM retina 1 are not pooled
retina_id_str_wt  = "WT_"  + string(retina_id_wt);
retina_id_str_hom = "HOM_" + string(retina_id_hom);
retina_unique     = [retina_id_str_wt; retina_id_str_hom];

% table: one row per cell; random intercept by unique retina (each biological retina separate)
gain   = [avg_wt; avg_hom];
dsi    = [pdnd_wt;     pdnd_hom];
geno   = [repmat("WT", numel(avg_wt), 1); repmat("HOM", numel(avg_hom), 1)];

tbl_lme = table(gain, dsi, categorical(geno), categorical(retina_unique), ...
    'VariableNames', {'Gain','DSI','Genotype','RetinaID'});

% fit: fixed effects Gain*Genotype; random intercept per biological retina (WT_1, HOM_1, etc. are distinct)
mdl_lme = fitlme(tbl_lme, 'Gain ~ DSI*Genotype + (1|RetinaID)');
disp(mdl_lme)
anova(mdl_lme)   % F-tests for fixed effects (Gain, Genotype, Gain:Genotype)

%% --- Helper: bootstrap mean & covariance (for centroid CI ellipse) ---

rng(0);                % reproducible bootstrap
nBoot = 5000;          % bootstrap iterations
alphaCI = 0.05;        % 95% CI
eps0 = 1e-6;           % safety for division
bootMeanCov = @(x,y) deal( ...
    mean([x y],1,'omitnan'), ...
    bootstrp(nBoot, @(idx) mean([x(idx) y(idx)],1,'omitnan'), (1:numel(x))') ...
);

ratio_wt  = norm_ND_wt  ./ max(norm_PD_wt,  eps0);
ratio_hom = norm_ND_hom ./ max(norm_PD_hom, eps0);

% Option: log transform (recommended if ratios span wide range)
useLog = true;
if useLog
    y_wt  = log10(ratio_wt);
    y_hom = log10(ratio_hom);
    ylab = 'log10(ND/PD)';
else
    y_wt  = ratio_wt;
    y_hom = ratio_hom;
    ylab = 'ND/PD';
end

x_wt  = norm_PD_wt;
x_hom = norm_PD_hom;

% Keep finite
ok_wt2  = isfinite(x_wt)  & isfinite(y_wt);
ok_hom2 = isfinite(x_hom) & isfinite(y_hom);
x_wt = x_wt(ok_wt2);   y_wt = y_wt(ok_wt2);
x_hom = x_hom(ok_hom2); y_hom = y_hom(ok_hom2);

% Bootstrap centroid + 95% CI (separate x/y CIs; easy to read)
[m2_wt,  boot2_wt]  = bootMeanCov(x_wt,  y_wt);
[m2_hom, boot2_hom] = bootMeanCov(x_hom, y_hom);

ci2_wt  = prctile(boot2_wt,  [100*alphaCI/2, 100*(1-alphaCI/2)]);
ci2_hom = prctile(boot2_hom, [100*alphaCI/2, 100*(1-alphaCI/2)]);

figure; hold on;

scatter(x_wt,  y_wt,  25, 'k', 'filled', ...
    'MarkerFaceAlpha', 0.18, 'MarkerEdgeAlpha', 0.18);
scatter(x_hom, y_hom, 25, [144 0 0]/255, 'filled', ...
    'MarkerFaceAlpha', 0.18, 'MarkerEdgeAlpha', 0.18);

% Centroids with CI bars
errorbar(m2_wt(1),  m2_wt(2),  m2_wt(2)-ci2_wt(1,2),  ci2_wt(2,2)-m2_wt(2), ...
    m2_wt(1)-ci2_wt(1,1),      ci2_wt(2,1)-m2_wt(1), 'ko', ...
    'MarkerSize',10,'LineWidth',2,'CapSize',12);

errorbar(m2_hom(1), m2_hom(2), m2_hom(2)-ci2_hom(1,2), ci2_hom(2,2)-m2_hom(2), ...
    m2_hom(1)-ci2_hom(1,1),     ci2_hom(2,1)-m2_hom(1), 'o', ...
    'Color',[144 0 0]/255,'MarkerFaceColor',[1 1 1], ...
    'MarkerSize',10,'LineWidth',2,'CapSize',12);

xlabel('PD / mean(all directions)');
ylabel(ylab);
% legend({'WT cells','HOM cells','WT mean ± 95% CI','HOM mean ± 95% CI'}, ...
%     'Location','northwest');

ax = gca;
ax.FontSize = 18;
ax.Box = 'off';
ax.LineWidth = 2;
title('Null/Preferred change (ND/PD) vs normalized PD');

hold off;

% e.g. after title('Selectivity vs gain all dir'); hold off;
str = sprintf('LME: Genotype p = %.4f\nGain p < 0.001, Gain×Genotype n.s. (p = %.2f)', ...
    0.00072741, 0.10643);
text(0.05, 0.95, str, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
    'FontSize', 11, 'Interpreter', 'none');



%% DSI PD-ND/PD+ND vs vector sum

% vect sum wt
Vx_wt = sum(ds_avg_wt.*cos(angles),2); % using not aligned vector
Vy_wt = sum(ds_avg_wt.*sin(angles),2);
V_wt = sqrt(Vx_wt.^2 + Vy_wt.^2); % magnitude

dsi_vecsum_wt = V_wt./sum(ds_avg_wt,2);


% vect sum ko
Vx_mut = sum(ds_avg_hom.*cos(angles),2); % using not aligned vector
Vy_mut = sum(ds_avg_hom.*sin(angles),2);
V_mut = sqrt(Vx_mut.^2 + Vy_mut.^2); % magnitude

dsi_vecsum_mut = V_mut./sum(ds_avg_hom,2);

% 
figure; hold on;

% WT
scatter(dsi_vecsum_wt, pdnd_wt, ...
    25, 'k', 'filled', ...
    'MarkerFaceAlpha', 0.25, ...
    'MarkerEdgeAlpha', 0.25);

% HOM
scatter(dsi_vecsum_mut, pdnd_hom, ...
    25, [144 0 0]/255, 'filled', ...
    'MarkerFaceAlpha', 0.25, ...
    'MarkerEdgeAlpha', 0.25);


plot([0 1], [0 1], 'k--', 'LineWidth', 2);

xlabel('vect sum');
ylabel('(PD - ND) / (PD + ND)');
xlim([0,1]);
%legend({'WT','HOM','No selectivity'}, 'Location','best');

ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

title('Selectivity vs vect sum');

hold off;

% median(dsi_vecsum_wt)
% median(dsi_vecsum_mut)
% pp = ranksum(dsi_vecsum_wt, dsi_vecsum_mut);
%%
figure('Color','w');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

% ================= WT =================
nexttile; hold on;

dscatter(dsi_vecsum_wt, pdnd_wt);
colormap(parula);
colorbar;

plot([0 1],[0 1],'k--','LineWidth',2);

xlabel('vect sum');
ylabel('(PD - ND) / (PD + ND)');
title('WT');

xlim([0 1]);
ylim([0 1]);   % adjust if needed

ax = gca;
ax.FontSize = 18;
ax.Box = 'off';
ax.LineWidth = 2;

% ================= HOM =================
nexttile; hold on;

dscatter(dsi_vecsum_mut, pdnd_hom);
colormap(parula);
colorbar;

plot([0 1],[0 1],'k--','LineWidth',2);

xlabel('vect sum');
ylabel('(PD - ND) / (PD + ND)');
title('HOM');

xlim([0 1]);
ylim([0 1]);

ax = gca;
ax.FontSize = 18;
ax.Box = 'off';
ax.LineWidth = 2;


%% Violinplot PD -ND
diff_wt = (PD_al_wt-ND_al_wt)./(PD_al_wt+ND_al_wt);
diff_hom = (PD_al_hom-ND_al_hom)./ (PD_al_hom+ND_al_hom);

% Combine data into a single matrix for plotting
data3 = [diff_wt; diff_hom];

% Create group labels
groups3 = [repmat({'DSI not norm wt'}, size(diff_wt));  
          repmat({'DSI not norm hom'}, size(diff_hom))];

% Specify the group order manually
groupOrder3 = {'DSI not norm wt', 'DSI not norm hom' };

viol3 = violinplot(data3, groups3, 'GroupOrder',groupOrder3);

% Assign colors manually
viol3(1,1).ViolinColor = {[0, 0, 0]}; 
viol3(1,2).ViolinColor = {[1, 0, 0]}; 



%% Auxiliary functions here

function data_thr = get_split_data(al_data, DSIs_data, thr1, thr2)

    % Auxiliary function
    data_thr = [];

    for ii = 1: size(al_data,1)
    
        data_i = al_data(ii,:);
        dsi_data_i = DSIs_data(ii);
    
        if dsi_data_i > thr1 && dsi_data_i < thr2
            data_thr = [data_thr;data_i];
        end
    end

end



function [bar_resp_ds_avg, PDs, thetas, DSIs, ds_dataset_all] = get_avg_ds_bar_response(data,data_dsi, in_case)
    
% in_case = 'ds_sig' for DSI > 0.3 and DSp <0.05
%in_case = 'dsp_sig' for DSI < 0.2 and DSp <0.05

    PDs = [];
    bars_resp_ds= [];
    thetas = [];
    DSIs = [];
    ds_dataset_all = [];
    min_frames = Inf;  
    
    for ii = 1:size(data,1)
    
        resp = data(ii).responses;
        bars = find(strcmp({resp.type}, 'big_bar')==1);
        if strcmp(in_case, 'ds_sig')
            dsi_idx = data_dsi(ii).idx_above_thr;
        end
        if strcmp(in_case, 'dsp_sig')
            dsi_idx = find(data_dsi(ii).DSp < 0.05 & data_dsi(ii).DSIs < 0.21);
        end
        PDs = [PDs; data_dsi(ii).PDs(dsi_idx)];
        thetas = [thetas; data_dsi(ii).vecTheta(dsi_idx)];
        DSIs = [DSIs; data_dsi(ii).DSIs(dsi_idx)];
        
        for jj = bars
            if resp(jj).stim_data.options.specParams.speed == 200 
                 dataset = resp(jj).dff; % get data (neuron*trials*direction*time)
                 ds_dataset = dataset(dsi_idx,:,:,:); % direction selective data
                 
                  % Update value for min frames to keep
                    current_frames = size(ds_dataset, 4);
                    if current_frames < min_frames
                        min_frames = current_frames;
                    end

                % Crop existing ds_dataset_all to min_frames 
                if isempty(ds_dataset_all)
                    
                    ds_dataset_all = ds_dataset(:,:,:,1:min_frames);
                else
                    if size(ds_dataset_all, 4) > min_frames
                        ds_dataset_all = ds_dataset_all(:,:,:,1:min_frames);
                    end
                    % Crop current ds_dataset to min_frames
                    ds_dataset_cropped = ds_dataset(:,:,:,1:min_frames);
                    % Concatenate along neuron dimension (dim 1)
%                     disp(size(ds_dataset_cropped));
                    ds_dataset_all = cat(1, ds_dataset_all, ds_dataset_cropped);
                end
                 avg_dataset = squeeze(mean(ds_dataset, 2)); %neuron*direction*time
                 %bar_resp_ds_avg = max(avg_dataset,[],3);%neuron*direction
                 bar_resp_ds_avg = mean(avg_dataset,3);
                 bars_resp_ds = [bars_resp_ds; bar_resp_ds_avg]; 
                 
            end
        end 
    end
    
    bar_resp_ds_avg = max(bars_resp_ds,[],3);
end


function aligned_responses = get_aligned_responses(responses,PDs, angles)

    aligned_responses = [];

    for n_cel = 1: size(responses,1)
        
        response = responses(n_cel,:);
        
        for n_angle = 1: size(angles,2)
            
            if angles(n_angle) == PDs(n_cel)
                
                if n_angle == 1
                    t_aligned = response;
                else if n_angle == size(angles,2)
                        t_aligned = [response(n_angle) response(1:n_angle-1)];
                else
                    t_aligned = [response(n_angle:end) response(1:n_angle-1)];
                end
                end
            end
        end
        
        aligned_responses = [aligned_responses; t_aligned];

    end   

end


function rotated_neurons = aligned_response_vectsum(neurons, angles,theta)

    % Preallocate for rotated responses
    rotated_neurons = zeros(size(neurons));
    
    % Loop through each neuron
    for n = 1:size(neurons, 1)
        responses = neurons(n, :); % Responses for the current neuron
        th = theta(n,:);
    
        % Rotate the angles to align vectorial sum to 0 degrees
        rotated_angles = mod(angles - th, 2*pi); % Ensure within [0, 2*pi]
        
        % Interpolate rotated responses (to shift the responses accordingly)
        rotated_responses = interp1(rotated_angles(1:end), responses, angles(1:end), 'linear', 'extrap');
        rotated_neurons(n,:) =  rotated_responses;
    end
end




