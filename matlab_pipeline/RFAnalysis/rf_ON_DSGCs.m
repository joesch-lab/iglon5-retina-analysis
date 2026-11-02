% Script to compare RF properties in wt and hom for ON DSGCS

%% load data
clear;
data_hom = load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf/all_rf_hom.mat').data;
data_wt = load('<DATA_ROOT>/thy1jrgeco8.5/rf/all_rf_wt.mat').data;


path_rf_wt = '<DATA_ROOT>/thy1jrgeco8.5/rf';
path_rf_hom = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf';


%% Plot spatial receptive field of ON and ON OFF cells
% select only cells above threshold

% idx DS cells
idx_DS_wt = find(data_wt.DSIs > 0.3 & data_wt.DSPs < 0.05);
idx_DS_hom = find(data_hom.DSIs > 0.3 & data_hom.DSPs < 0.05);

% gaussian fit - get peak2noise
peak2noiselog_wt = {data_wt.gaussfit_data.peak2noise_log};
peak2noiselog_wt(cellfun(@isempty, peak2noiselog_wt)) = {0}; % Replace empty cells with zero
peak2noiselog_wt = cell2mat(peak2noiselog_wt);

peak2noiselog_hom = {data_hom.gaussfit_data.peak2noise_log};
peak2noiselog_hom(cellfun(@isempty, peak2noiselog_hom)) = {0}; % Replace empty cells with zero
peak2noiselog_hom = cell2mat(peak2noiselog_hom);

% peaks2noise DS cells
peak2noiselog_wt_ds = peak2noiselog_wt(1,idx_DS_wt);
peak2noiselog_hom_ds = peak2noiselog_hom(1,idx_DS_hom); 
      
% idx ds cells above dB >15 - good SNR as in Gupta 2023, Nature Neurosci
idx_wt_SNR_ds = find(peak2noiselog_wt_ds>15);
idx_hom_SNR_ds = find(peak2noiselog_hom_ds>15);

% DS and SNR significant
ii_wt = idx_DS_wt(idx_wt_SNR_ds); 
ii_hom = idx_DS_hom(idx_hom_SNR_ds); 

% select id of only DS cells significant
id_ds_wt = data_wt.id_ON_and_ONOFF(ii_wt);
id_ds_hom = data_hom.id_ON_and_ONOFF(ii_hom);


% %% display all ON cells
% id_ds = id_ds_hom;
% data = data_hom;
% idx_sig = ii_hom;
% 
% 
% sign_splitrf = data.splitrf(idx_sig);
% 
% figure;
% tiledlayout('flow')
% for ii = 1 :size(id_ds,1)
%     
%     % ON cells
%     if id_ds(ii) == 1
% 
%         spatial = sign_splitrf{ii}.spatial;
%         
%         nexttile;
%         imagesc(spatial, [-0.3 0.3]);
%         axis square;
%         hold on 
% 
%         colormap(flipud(othercolor("RdBu11")));
%         colorbar
% 
% 
%     end
% end

%% Get average spatial RF for ON cells

idx_ON_wt = find(id_ds_wt==1);
idx_ON_hom = find(id_ds_hom==1);

% SNR and DS
theta_wt = data_wt.theta(ii_wt);
theta_hom = data_hom.theta(ii_hom);
% ON DS
theta_wt = theta_wt(idx_ON_wt);
theta_hom = theta_hom(idx_ON_hom);

[u_wt, v_wt] = pol2cart(theta_wt, ones(size(theta_wt,1),1));
[u_hom, v_hom] = pol2cart(theta_hom, ones(size(theta_hom,1),1));

% SNR and DS
split_ds_wt = data_wt.splitrf(1,ii_wt);
split_ds_hom = data_hom.splitrf(1,ii_hom);
% ON DS
split_ds_wt = split_ds_wt(1,idx_ON_wt);
split_ds_hom = split_ds_hom(1,idx_ON_hom);


% get spatial rf
spatial_wt = cellfun(@(x) x.spatial, split_ds_wt, 'UniformOutput', false);
spatial_wt = cat(3, spatial_wt{:});
spatial_hom = cellfun(@(x) x.spatial, split_ds_hom, 'UniformOutput', false);
spatial_hom = cat(3, spatial_hom{:});

wt_aligned = align_and_average_matrices(u_wt, v_wt, spatial_wt,1,zeros(size(spatial_wt,3),1));
axis image

hom_aligned = align_and_average_matrices(u_hom, v_hom, spatial_hom,1,zeros(size(spatial_wt,3),1));
axis image

%% example cell plot

% WT\
id =6;
figure;
imagesc(wt_aligned(:,:,id),[-0.5 0.5]);
colormap(othercolor('RdBu7'));
axis square;
set(gca,'xtick',[])
set(gca,'ytick',[])


X = squeeze(wt_aligned(20:80,:,id));
X(X==0) = NaN;                
A = mean(X, 1, 'omitnan');     
A = A/min(A);
figure; 
plot(A, 'k', LineWidth=2)
xlabel('x(micro m)')
ylabel Intensity
xlim([25 85])
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;
ax.TickDir = 'out';      % ticks outside
ax.TickLength = [0.02 0.02];   % optional: longer outside ticks
%ax.YDir = 'reverse';     % invert y-axis


% HOM\
id =24;
figure;
imagesc(hom_aligned(:,:,id),[-0.5 0.5]);
colormap(othercolor('RdBu7'));
axis square;
set(gca,'xtick',[])
set(gca,'ytick',[])


X = squeeze(hom_aligned(20:80,:,id));
X(X==0) = NaN;                
A = mean(X, 1, 'omitnan');
A = A/min(A);
figure; 
plot(A, 'k', LineWidth=2)
xlabel('x(micro m)')
ylabel Intensity
xlim([25 85])
ylim([-1.5 1])
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;
ax.TickDir = 'out';      % ticks outside
ax.TickLength = [0.02 0.02];   % optional: longer outside ticks
%ax.YDir = 'reverse';     % invert y-axis

%% Centre size quantification for ON cells

centermask_wt = {data_wt.gaussfit_data.center_mask};
centermask_hom = {data_hom.gaussfit_data.center_mask};

surroundmask_wt = {data_wt.gaussfit_data.surround_mask};
surroundmask_hom = {data_hom.gaussfit_data.surround_mask};

rf_around_pk_wt = {data_wt.gaussfit_data.RFaroundpeak};
rf_around_pk_hom = {data_hom.gaussfit_data.RFaroundpeak};


[centSize_ds_wt,surrSize_ds_wt,ratio_wt] = get_area_center_surround_ON_cells( ...
    centermask_wt,surroundmask_wt,idx_DS_wt,idx_wt_SNR_ds,idx_ON_wt,rf_around_pk_wt);
[centSize_ds_hom,surrSize_ds_hom,ratio_hom] = get_area_center_surround_ON_cells( ...
    centermask_hom,surroundmask_hom,idx_DS_hom,idx_hom_SNR_ds,idx_ON_hom,rf_around_pk_hom);

% FOV indices for ON DS cells (same order as centSize_ds_*)
FOV_on_ds_wt  = data_wt.FOVs(ii_wt(idx_ON_wt));
FOV_on_ds_hom = data_hom.FOVs(ii_hom(idx_ON_hom));

% conversion factors
pixelSize_mm = 10 / 1000; % checkers with 10 um/pixel resolution
pixelArea_mm2 = pixelSize_mm^2;


nn = 2000;
i_cent_ds_w = find(centSize_ds_wt<nn);
i_cent_ds_h = find(centSize_ds_hom<nn);


%plot_histogram_comparison(centSize_ds_wt(i_cent_ds_w).*pixelArea_mm2,centSize_ds_hom(i_cent_ds_h).*pixelArea_mm2, [], 'center Size DS (mm^2)', 0.01)

% Extract values after applying your <nn filter
i_cent_ds_wt_vals  = centSize_ds_wt(i_cent_ds_w).*pixelArea_mm2;
i_cent_ds_hom_vals = centSize_ds_hom(i_cent_ds_h).*pixelArea_mm2;

% Means
m_wt  = mean(i_cent_ds_wt_vals);
m_hom = mean(i_cent_ds_hom_vals);

% X positions for jittered scatter
x_wt  = ones(size(i_cent_ds_wt_vals)) * 1;
x_hom = ones(size(i_cent_ds_hom_vals)) * 2;

% Add small jitter so points don’t overlap perfectly
jitter_strength = 0.08;
x_wt  = x_wt  + randn(size(x_wt))  * jitter_strength;
x_hom = x_hom + randn(size(x_hom)) * jitter_strength;

figure; hold on;

% Scatter points
scatter(x_wt,  i_cent_ds_wt_vals,  35, 'filled', 'MarkerFaceAlpha',0.6, 'MarkerFaceColor','#000000', 'MarkerEdgeColor','#000000');
scatter(x_hom, i_cent_ds_hom_vals, 35, 'filled', 'MarkerFaceAlpha',0.6, "Color", "#900000",'MarkerFaceColor','#900000', 'MarkerEdgeColor','#900000');

% Plot mean lines
plot([0.7 1.3], [m_wt  m_wt], 'k-', 'LineWidth', 4 , "Color",'#000000');
plot([1.7 2.3], [m_hom m_hom], 'k-', 'LineWidth', 4, "Color", "#900000");

% Formatting
xlim([0.5 2.5]);
set(gca,'XTick',[1 2],'XTickLabel',{'WT','HOM'});
ylabel('center Size DS (mm^2)');
title('Center size for ON DS cells (scatter + mean)');
% Customize axes
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;


hold off;

%%

plot_histogram_comparison(i_cent_ds_wt_vals, i_cent_ds_hom_vals, [], 'centre size [mm^2]', 0.01)


%% Statistics: mixed-effect model (FOV as random effect) for centre size
% FOV_id differentiates e.g. wt FOV1 vs hom FOV1 (wt_1, hom_1, wt_2, hom_2, ...)
FOV_cent_wt  = FOV_on_ds_wt(i_cent_ds_w);
FOV_cent_hom = FOV_on_ds_hom(i_cent_ds_h);
FOV_id_cent_wt  = arrayfun(@(f) sprintf('wt_%d', f), FOV_cent_wt(:), 'UniformOutput', false);
FOV_id_cent_hom = arrayfun(@(f) sprintf('hom_%d', f), FOV_cent_hom(:), 'UniformOutput', false);
tbl_cent = table(...
    [i_cent_ds_wt_vals(:); i_cent_ds_hom_vals(:)], ...
    [repmat({'wt'}, numel(i_cent_ds_wt_vals), 1); repmat({'hom'}, numel(i_cent_ds_hom_vals), 1)], ...
    [FOV_id_cent_wt; FOV_id_cent_hom], ...
    'VariableNames', {'CenterSize', 'Genotype', 'FOV_id'});
tbl_cent.FOV_id = categorical(tbl_cent.FOV_id);
lme_cent = fitlme(tbl_cent, 'CenterSize ~ Genotype + (1|FOV_id)');
disp('Mixed-effect model: Center size ~ Genotype + (1|FOV_id)');
disp(lme_cent);
% Optional: Mann-Whitney for comparison
[p, h, stats] = ranksum(i_cent_ds_wt_vals, i_cent_ds_hom_vals);
z = stats.zval;
n1 = numel(i_cent_ds_wt_vals);
n2 = numel(i_cent_ds_hom_vals);
r = z / sqrt(n1 + n2);  % effect size r



%% Surround/centre ratio based on gaussian mask (ON DS)

% ratios for the same cells you kept for centre-size (i_cent_ds_*)
sur_wt_vals  = ratio_wt(i_cent_ds_w);
sur_hom_vals = ratio_hom(i_cent_ds_h);
% 
% idx_excl_wt = find(sur_wt_vals>2);
% idx_excl_hom = find(sur_wt_vals>2);
% 
% sur_wt_vals(idx_excl_wt) = [];
% sur_hom_vals(idx_excl_hom) = [];

% histogram for surround/centre ratio
plot_histogram_comparison(sur_wt_vals, sur_hom_vals, [], ...
    'surround/center ratio (gaussian mask, ON DS)', 0.01);

% Linear mixed-effect model: SurrCentRatio ~ Genotype + (1|FOV_id)
FOV_sur_wt  = FOV_on_ds_wt(i_cent_ds_w);
FOV_sur_hom = FOV_on_ds_hom(i_cent_ds_h);

FOV_id_sur_wt  = arrayfun(@(f) sprintf('wt_%d',  f), FOV_sur_wt(:),  'UniformOutput', false);
FOV_id_sur_hom = arrayfun(@(f) sprintf('hom_%d', f), FOV_sur_hom(:), 'UniformOutput', false);

% FOV_id_sur_wt(idx_excl_wt) = [];
% FOV_id_sur_hom(idx_excl_hom) = [];

tbl_sur = table(...
    [sur_wt_vals(:);  sur_hom_vals(:)], ...
    [repmat({'wt'},  numel(sur_wt_vals),  1); ...
     repmat({'hom'}, numel(sur_hom_vals), 1)], ...
    [FOV_id_sur_wt; FOV_id_sur_hom], ...
    'VariableNames', {'SurrCentRatio', 'Genotype', 'FOV_id'});

tbl_sur.FOV_id = categorical(tbl_sur.FOV_id);

lme_sur = fitlme(tbl_sur, 'SurrCentRatio ~ Genotype + (1|FOV_id)');
disp('Mixed-effect model (ON DS): SurrCentRatio ~ Genotype + (1|FOV_id)');
disp(lme_sur);

% %%
% % Split by genotype
% T_wt  = tbl_sur(strcmp(tbl_sur.Genotype,'wt'), :);
% T_hom = tbl_sur(strcmp(tbl_sur.Genotype,'hom'), :);
% 
% % Per‑FOV means (one value per retina/FOV)
% wt_means  = grpstats(T_wt,  'FOV_id', 'mean', 'DataVars', 'SurrCentRatio');
% hom_means = grpstats(T_hom, 'FOV_id', 'mean', 'DataVars', 'SurrCentRatio');
% % In newer MATLAB you can also use:
% % wt_means  = groupsummary(T_wt,  'FOV_id', 'mean', 'SurrCentRatio');
% % hom_means = groupsummary(T_hom, 'FOV_id', 'mean', 'SurrCentRatio');
% 
% % Plot per‑FOV means as points for WT and HOM
% figure; hold on;
% 
% x_wt  = ones(height(wt_means),1);       % x = 1 for all WT FOVs
% x_hom = ones(height(hom_means),1)*2;    % x = 2 for all HOM FOVs
% 
% scatter(x_wt,  wt_means.mean_SurrCentRatio, 35, 'k',      'filled');
% scatter(x_hom, hom_means.mean_SurrCentRatio, 35, [0.6 0 0], 'filled');
% 
% % Optionally add genotype means across FOVs
% m_wt  = mean(wt_means.mean_SurrCentRatio);
% m_hom = mean(hom_means.mean_SurrCentRatio);
% plot([0.7 1.3], [m_wt  m_wt],  'k-', 'LineWidth', 2);
% plot([1.7 2.3], [m_hom m_hom], 'k-', 'LineWidth', 2, 'Color',[0.6 0 0]);
% 
% xlim([0.5 2.5]);
% set(gca, 'XTick',[1 2], 'XTickLabel',{'WT','HOM'});
% ylabel('FOV mean surround/center ratio');
% ax = gca; ax.FontSize = 20; ax.Box = 'off'; ax.LineWidth = 2;
% hold off;

%% Spatial RF profile: ND and PD surround assymetry.

%%%%% From HERE work on the spatial RF profile:

% average across x axis (columns correspond to ON-OFF DS cells in the same
% order as FOV_on_ds_wt / FOV_on_ds_hom)
wt_project(:,:)  = mean(wt_aligned,1);
hom_project(:,:) = mean(hom_aligned,1);


% denoise traces and keep mapping to original cell indices
idx_valid_wt  = [];
idx_valid_hom = [];

c = 1;
for i = 1:size(wt_project,2)
    I = find(wt_project(:,i) == min(wt_project(:,i)));
    if I > 35 && I < 65
        denoised_wt_project(:,c) = wt_project(:,i);
        idx_valid_wt(c)          = i;   % original column index
        c = c + 1;
    end
end
norm_wt_project = -denoised_wt_project ./ repmat(min(denoised_wt_project), [101 1]);


c = 1;
for i = 1:size(hom_project,2)
    I = find(hom_project(:,i) == min(hom_project(:,i)));
    if I > 35 && I < 65
        denoised_hom_project(:,c) = hom_project(:,i);
        idx_valid_hom(c)          = i; 
        c = c + 1;
    end
end
norm_hom_project = -denoised_hom_project ./ repmat(min(denoised_hom_project), [101 1]);


% shift peaks to be in the centre
for i=1:size(norm_wt_project,2)
    I = find(norm_wt_project(:,i) == min(norm_wt_project(:,i)));

    shift_wt_project(:,i)=circshift(norm_wt_project(:,i),50-I);
end
norm_shift_project_wt = -shift_wt_project./repmat(min(shift_wt_project),[101 1]);

for i=1:size(norm_hom_project,2)
    I = find(norm_hom_project(:,i) == min(norm_hom_project(:,i)));

    shift_hom_project(:,i)=circshift(norm_hom_project(:,i),50-I);
end
norm_shift_project_hom = -shift_hom_project./repmat(min(shift_hom_project),[101 1]);

% % rmv noisy traces (and keep mapping consistent)
% remove = [34, 35, 130, 136, 150, 173];
% remove = [];
% norm_shift_project_wt(:,remove) = [];
% idx_valid_wt(remove)            = [];

% rmv noisy traces based on large PD/ND surround (> max(wt)), keep mapping consistent
idx_as = 50;  % same split as below
% compute max surround in ND (20:idx_as) and PD (idx_as:80) for each column
nd_max = max(norm_shift_project_wt(20:idx_as, :), [], 1);   % ND flank
pd_max = max(norm_shift_project_wt(idx_as:80, :), [], 1);   % PD flank
% mark columns where either ND or PD surround exceeds 
remove = find(nd_max > max(sur_wt_vals) | pd_max > max(sur_wt_vals));
% drop those traces and their corresponding cell indices
norm_shift_project_wt(:, remove) = [];
idx_valid_wt(remove)             = [];

% compute max surround in ND (20:idx_as) and PD (idx_as:80) for each column
nd_max_hom = max(norm_shift_project_hom(20:idx_as, :), [], 1);   % ND flank
pd_max_hom = max(norm_shift_project_hom(idx_as:80, :), [], 1);   % PD flank
% mark columns where either ND or PD surround exceeds 
remove = find(nd_max_hom > max(sur_hom_vals) | pd_max_hom > max(sur_hom_vals));
% drop those traces and their corresponding cell indices
norm_shift_project_hom(:, remove) = [];
idx_valid_hom(remove)             = [];



% Plot average projection
figure
plot(mean(norm_shift_project_wt'),'k', 'LineWidth', 2)
hold on
plot(mean(norm_shift_project_hom'),'r', 'LineWidth', 2)
title('average - centered')


xlabel('x');
ylabel('Mean Normalized Intensity');

% Customize axes
xlim([0,101])
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;


set(gca, 'YDir','reverse')

% Compute 95th percentile for surround intensity
idx_as = 50;
pcl_null = prctile(norm_shift_project_wt(20:idx_as,:),95); %exclude far noise
pcl_pref = prctile(norm_shift_project_wt(idx_as:80,:),95); %exclude far noise
asymmetry_idx_wt = (pcl_pref-pcl_null)./(pcl_pref+pcl_null);


pcl_null_h = prctile(norm_shift_project_hom(20:idx_as,:),95);
pcl_pref_h = prctile(norm_shift_project_hom(idx_as:80,:),95);
asymmetry_idx_hom = (pcl_pref_h-pcl_null_h)./(pcl_pref_h+pcl_null_h);

% % Compute as average
% pcl_null = mean(norm_shift_project_wt(10:40,:));
% pcl_pref = mean(norm_shift_project_wt(61:90,:));
% asymmetry_idx_wt = (pcl_pref-pcl_null)./(pcl_pref+pcl_null);
% 
% 
% pcl_null_h =mean(norm_shift_project_hom(10:40,:));
% pcl_pref_h = mean(norm_shift_project_hom(61:90,:));
% asymmetry_idx_hom = (pcl_pref_h-pcl_null_h)./(pcl_pref_h+pcl_null_h);



figure; hold on;

% WT
scatter(pcl_null, pcl_pref, ...
    25, 'k', 'filled', ...
    'MarkerFaceAlpha', 0.25, ...
    'MarkerEdgeAlpha', 0.25);

% HOM
scatter(pcl_null_h, pcl_pref_h, ...
    25, [144 0 0]/255, 'filled', ...
    'MarkerFaceAlpha', 0.25, ...
    'MarkerEdgeAlpha', 0.25);


plot([-0.5 2.5], [-0.5 2.5], 'k--', 'LineWidth', 2);

% ---- WT mean and SD ----
mu_wt_null = mean(pcl_null);
mu_wt_pref = mean(pcl_pref);
sd_wt_null = std(pcl_null);
sd_wt_pref = std(pcl_pref);

% Plot WT mean point
plot(mu_wt_null, mu_wt_pref, 'ko', 'MarkerFaceColor','k', 'MarkerSize',8);

% WT horizontal SD bar (ND direction)
plot([mu_wt_null - sd_wt_null, mu_wt_null + sd_wt_null], ...
     [mu_wt_pref,              mu_wt_pref], ...
     'k-', 'LineWidth', 2);

% WT vertical SD bar (PD direction)
plot([mu_wt_null, mu_wt_null], ...
     [mu_wt_pref - sd_wt_pref, mu_wt_pref + sd_wt_pref], ...
     'k-', 'LineWidth', 2);

% ---- HOM mean and SD ----
mu_hom_null = mean(pcl_null_h);
mu_hom_pref = mean(pcl_pref_h);
sd_hom_null = std(pcl_null_h);
sd_hom_pref = std(pcl_pref_h);

% Plot HOM mean point
plot(mu_hom_null, mu_hom_pref, 'o', 'Color',[144 0 0]/255, ...
     'MarkerFaceColor',[144 0 0]/255, 'MarkerSize',8);

% HOM horizontal SD bar (ND direction)
plot([mu_hom_null - sd_hom_null, mu_hom_null + sd_hom_null], ...
     [mu_hom_pref,               mu_hom_pref], ...
     'Color',[144 0 0]/255, 'LineWidth', 2);

% HOM vertical SD bar (PD direction)
plot([mu_hom_null, mu_hom_null], ...
     [mu_hom_pref - sd_hom_pref, mu_hom_pref + sd_hom_pref], ...
     'Color',[144 0 0]/255, 'LineWidth', 2);

xlabel('ND surround intensity');
ylabel('PD surround intensity');

%xlim([0,1.5]);
axis([-0.5 2 -0.5 2])
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

title('PD vs ND surround intensity (ON-OFF DS)');

hold off;

%% comparing distributions
%plot_histogram_comparison(asymmetry_idx_wt, asymmetry_idx_hom, [], 'surround assimmetry', 0.2)
% boxplot of the asymmetry index:
Y = [asymmetry_idx_wt(:); asymmetry_idx_hom(:)];
    G = [repmat({'wt'},  numel(asymmetry_idx_wt),  1); ...
         repmat({'hom'}, numel(asymmetry_idx_hom), 1)];
    positions = [1, 2];

figure;
bh = boxplot(Y,G,'BoxStyle','outline', 'Colors','k', 'Widths', 0.6, 'Symbol','');
hold on
set(gca,'FontSize',16);
set(bh,'LineWidth', 2);
ylabel('asymmetry idx')

% x_scatter = [ones(numel(asymmetry_idx_wt),1)*positions(1); ...
%                  ones(numel(asymmetry_idx_hom),1)*positions(2)];
% y_scatter = [asymmetry_idx_wt(:); asymmetry_idx_hom(:)];
% 
% jitterAmount = 0.15;
% x_scatter = x_scatter + (rand(size(x_scatter))-0.5) * 2 * jitterAmount;
% scatter(x_scatter, y_scatter, 10, 'k', 'filled');

ylim([-3  3])
% Customize axes
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

%% Mixed effect model stat.
% Mixed-effect model for PD/ND surround intensities in ON-OFF DS cells
% (unnormalized values used in the PD vs ND scatter above).
% Uses the exact original cell indices (via idx_valid_wt / idx_valid_hom)
% to assign FOVs and Cell IDs.

n_wt  = numel(pcl_null);    % number of WT cells contributing to PD/ND stats
n_hom = numel(pcl_null_h);  % number of HOM cells

% Preallocate repeated-measures arrays: 2 rows per cell (ND, PD)
L = 2 * (n_wt + n_hom);
SurroundIntensity = zeros(L, 1);
Genotype_rm       = cell(L, 1);
Direction         = cell(L, 1);
FOV_id_rm         = cell(L, 1);
Cell_id           = zeros(L, 1);

row = 0;

% WT cells
for i = 1:n_wt
    orig_idx = idx_valid_wt(i);  % original ON-OFF DS cell index for this column
    % ND row
    row = row + 1;
    SurroundIntensity(row) = pcl_null(i);
    Genotype_rm{row}       = 'wt';
    Direction{row}         = 'ND';
    FOV_id_rm{row}         = sprintf('wt_%d', FOV_on_ds_wt(orig_idx));
    Cell_id(row)           = orig_idx;

    % PD row
    row = row + 1;
    SurroundIntensity(row) = pcl_pref(i);
    Genotype_rm{row}       = 'wt';
    Direction{row}         = 'PD';
    FOV_id_rm{row}         = sprintf('wt_%d', FOV_on_ds_wt(orig_idx));
    Cell_id(row)           = orig_idx;
end

% HOM cells
for i = 1:n_hom
    orig_idx = idx_valid_hom(i);
    % ND row
    row = row + 1;
    SurroundIntensity(row) = pcl_null_h(i);
    Genotype_rm{row}       = 'hom';
    Direction{row}         = 'ND';
    FOV_id_rm{row}         = sprintf('hom_%d', FOV_on_ds_hom(orig_idx));
    Cell_id(row)           = n_wt + orig_idx;

    % PD row
    row = row + 1;
    SurroundIntensity(row) = pcl_pref_h(i);
    Genotype_rm{row}       = 'hom';
    Direction{row}         = 'PD';
    FOV_id_rm{row}         = sprintf('hom_%d', FOV_on_ds_hom(orig_idx));
    Cell_id(row)           = n_wt + orig_idx;
end

% Build table for LME
tbl_rm = table(...
    SurroundIntensity, ...
    categorical(Genotype_rm), ...
    categorical(Direction), ...
    categorical(FOV_id_rm), ...
    categorical(Cell_id), ...
    'VariableNames', {'SurroundIntensity', 'Genotype', 'Direction', 'FOV_id', 'Cell_id'});

% Full model: main effects of Genotype and Direction, plus interaction,
% with random intercepts for FOV and Cell.
lme_pdnd = fitlme(tbl_rm, ...
    'SurroundIntensity ~ Genotype * Direction + (1|FOV_id) + (1|Cell_id)');

disp('Mixed-effect model (ON-OFF DS): SurroundIntensity ~ Genotype * Direction + (1|FOV_id) + (1|Cell_id)');
disp('  Genotype term: overall WT vs HOM difference in surround strength');
disp('  Direction term: PD vs ND difference (pooled across genotypes)');
disp('  Genotype:Direction term: whether PD–ND difference differs by genotype');
disp(lme_pdnd);

%% Supl. 
figure
imagesc(-1*norm_shift_project_wt')
colormap(flipud(othercolor('RdBu7')));
clim([-1.3 1]);

figure
imagesc(-1*norm_shift_project_hom')
colormap(flipud(othercolor('RdBu7')));
clim([-1.3 1]);

% %%
% figure
% plot(norm_shift_project_wt(:,4)')


%% Plot sorted by surround strength


% WT: match cells between centre-size selection (i_cent_ds_w) and profile subset (idx_valid_wt)
[tf_w, loc_w]   = ismember(i_cent_ds_w, idx_valid_wt);
sur_wt_match    = sur_wt_vals(tf_w);
cols_w          = loc_w(tf_w);
[~, order_w]    = sort(sur_wt_match);
wt_sorted       = norm_shift_project_wt(:, cols_w(order_w));

% HOM: same matching for hom cells
[tf_h, loc_h]   = ismember(i_cent_ds_h, idx_valid_hom);
sur_hom_match   = sur_hom_vals(tf_h);
cols_h          = loc_h(tf_h);
[~, order_h]    = sort(sur_hom_match);
hom_sorted      = norm_shift_project_hom(:, cols_h(order_h));

figure
imagesc(wt_sorted')
colormap(flipud(othercolor('RdBu7')));
clim([-1.3 1.3]);

figure
imagesc(hom_sorted')
colormap(flipud(othercolor('RdBu7')));
clim([-1.3 1.3]);



