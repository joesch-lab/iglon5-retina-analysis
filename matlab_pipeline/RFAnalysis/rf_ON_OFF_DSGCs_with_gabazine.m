% Script to compare RF properties in wt and hom for ON-OFF DSGCs,
% plus paired WT before / after gabazine.

%% load data
clear;
data_hom = load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf/all_rf_hom.mat').data;
data_wt = load('<DATA_ROOT>/thy1jrgeco8.5/rf/all_rf_wt.mat').data;


path_rf_wt = '<DATA_ROOT>/thy1jrgeco8.5/rf';
path_rf_hom = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf';

this_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(this_dir);
addpath(fullfile(repo_root, 'general_functions'));
addpath(fullfile(repo_root, 'receptive_fields'));
addpath('<REPO_ROOT>/analysis_retina_from_Div/from_mathworks_file_exchange/othercolor');

DSI_thr = 0.3;
DSp_thr = 0.05;
SNR_thr_dB = 15;
cent_size_max_px = 2000;
pixelSize_mm = 10 / 1000;
pixelArea_mm2 = pixelSize_mm^2;

col_wt = [0 0 0];
col_hom = [144 0 0] / 255;
col_gb = [0.5 0.5 0.5];
col_ga = [29 43 145] / 255;   % #1d2b91
group_cols = {col_wt, col_hom, col_gb, col_ga};
group_labels = {'WT', 'HOM', 'WT before', 'WT after'};


%% Select DS cells with good SNR (same criteria as ON script)

% idx DS cells
idx_DS_wt = find(data_wt.DSIs > DSI_thr & data_wt.DSPs < DSp_thr);
idx_DS_hom = find(data_hom.DSIs > DSI_thr & data_hom.DSPs < DSp_thr);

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
idx_wt_SNR_ds = find(peak2noiselog_wt_ds>SNR_thr_dB);
idx_hom_SNR_ds = find(peak2noiselog_hom_ds>SNR_thr_dB);

% DS and SNR significant
ii_wt = idx_DS_wt(idx_wt_SNR_ds);
ii_hom = idx_DS_hom(idx_hom_SNR_ds);

% select id of only DS cells significant
id_ds_wt = data_wt.id_ON_and_ONOFF(ii_wt);
id_ds_hom = data_hom.id_ON_and_ONOFF(ii_hom);


%% Get average spatial RF for ON-OFF cells

idx_ONOFF_wt = find(id_ds_wt==2);
idx_ONOFF_hom = find(id_ds_hom==2);

% theta for ON-OFF DS
theta_wt = data_wt.theta(ii_wt);
theta_hom = data_hom.theta(ii_hom);
theta_wt = theta_wt(idx_ONOFF_wt);
theta_hom = theta_hom(idx_ONOFF_hom);

[u_wt, v_wt] = pol2cart(theta_wt, ones(size(theta_wt,1),1));
[u_hom, v_hom] = pol2cart(theta_hom, ones(size(theta_hom,1),1));

% split RF for ON-OFF DS
split_ds_wt = data_wt.splitrf(1,ii_wt);
split_ds_hom = data_hom.splitrf(1,ii_hom);
split_ds_wt = split_ds_wt(1,idx_ONOFF_wt);
split_ds_hom = split_ds_hom(1,idx_ONOFF_hom);


% get spatial rf
spatial_wt = cellfun(@(x) x.spatial, split_ds_wt, 'UniformOutput', false);
spatial_wt = cat(3, spatial_wt{:});
spatial_hom = cellfun(@(x) x.spatial, split_ds_hom, 'UniformOutput', false);
spatial_hom = cat(3, spatial_hom{:});

wt_aligned = align_and_average_matrices(u_wt, v_wt, spatial_wt,1,zeros(size(spatial_wt,3),1));
axis image

hom_aligned = align_and_average_matrices(u_hom, v_hom, spatial_hom,1,zeros(size(spatial_wt,3),1));
axis image


%% Centre size quantification for ON-OFF cells

centermask_wt = {data_wt.gaussfit_data.center_mask};
centermask_hom = {data_hom.gaussfit_data.center_mask};

surroundmask_wt = {data_wt.gaussfit_data.surround_mask};
surroundmask_hom = {data_hom.gaussfit_data.surround_mask};

rf_around_pk_wt = {data_wt.gaussfit_data.RFaroundpeak};
rf_around_pk_hom = {data_hom.gaussfit_data.RFaroundpeak};


[centSize_ds_wt_onoff, surrSize_ds_wt_onoff, ratio_wt] = get_area_center_surround_ON_cells( ...
    centermask_wt, surroundmask_wt, idx_DS_wt, idx_wt_SNR_ds, idx_ONOFF_wt,rf_around_pk_wt);

[centSize_ds_hom_onoff, surrSize_ds_hom_onoff, ratio_hom] = get_area_center_surround_ON_cells( ...
    centermask_hom, surroundmask_hom, idx_DS_hom, idx_hom_SNR_ds, idx_ONOFF_hom,rf_around_pk_hom);



% FOV indices for ON-OFF DS cells (same order as centSize_ds_*_onoff)
FOV_on_ds_wt  = data_wt.FOVs(ii_wt(idx_ONOFF_wt));
FOV_on_ds_hom = data_hom.FOVs(ii_hom(idx_ONOFF_hom));

nn = cent_size_max_px;
i_cent_onoff_w = find(centSize_ds_wt_onoff < nn);
i_cent_onoff_h = find(centSize_ds_hom_onoff < nn);

onoff_wt_vals  = centSize_ds_wt_onoff(i_cent_onoff_w)  .* pixelArea_mm2;
onoff_hom_vals = centSize_ds_hom_onoff(i_cent_onoff_h) .* pixelArea_mm2;


%% WT gabazine: matched ON-OFF DS cells (defined on before)

experiment_root = '<DATA_ROOT>/gabazine experiment/after_projector_change';
skip_folder_tokens = {'bad retinas', 'not good'};
pairs = discover_gabazine_pairs(experiment_root, skip_folder_tokens);
pairs = pairs(strcmp({pairs.genotype}, 'WT'));
fprintf('\nWT gabazine FOV pairs: %d\n', numel(pairs));

target_xy = [size(spatial_wt, 1), size(spatial_wt, 2)];
gaba = collect_wt_gabazine_onoff(pairs, DSI_thr, DSp_thr, SNR_thr_dB, target_xy);
has_gaba = ~isempty(gaba.cent_px_b);
fprintf('WT gabazine ON-OFF cells kept: %d\n', numel(gaba.cent_px_b));

if has_gaba
    ok_cent_g = gaba.cent_px_b < nn & gaba.cent_px_a < nn ...
        & isfinite(gaba.cent_px_b) & isfinite(gaba.cent_px_a);
    onoff_gb_vals = gaba.cent_px_b(ok_cent_g) .* pixelArea_mm2;
    onoff_ga_vals = gaba.cent_px_a(ok_cent_g) .* pixelArea_mm2;
    FOV_g_cent = gaba.fov_id(ok_cent_g);
    sur_gb_vals = gaba.ratio_b(ok_cent_g);
    sur_ga_vals = gaba.ratio_a(ok_cent_g);

    [u_gb, v_gb] = pol2cart(gaba.theta_b, ones(size(gaba.theta_b)));
    gb_aligned = align_and_average_matrices(u_gb, v_gb, gaba.spatial_b, 1, zeros(size(gaba.spatial_b, 3), 1));
    ga_aligned = align_and_average_matrices(u_gb, v_gb, gaba.spatial_a, 1, zeros(size(gaba.spatial_a, 3), 1));
else
    onoff_gb_vals = [];
    onoff_ga_vals = [];
    FOV_g_cent = [];
    sur_gb_vals = [];
    sur_ga_vals = [];
    gb_aligned = [];
    ga_aligned = [];
    warning('No WT gabazine ON-OFF cells passed DS / SNR / ON-OFF filters.');
end


%% Centre size scatter: WT, HOM, WT before, WT after

plot_scatter_groups({onoff_wt_vals, onoff_hom_vals, onoff_gb_vals, onoff_ga_vals}, ...
    group_cols, group_labels, 'center Size DS (mm^2)', ...
    'Center size for ON-OFF DS cells (scatter + mean)');

plot_histogram_comparison(onoff_wt_vals, onoff_hom_vals, [], 'centre size [mm^2]', 0.01)


%% Statistics: mixed-effect model (FOV as random effect) for centre size (ON-OFF)
% FOV_id differentiates e.g. wt FOV1 vs hom FOV1 (wt_1, hom_1, wt_2, hom_2, ...)
FOV_cent_wt  = FOV_on_ds_wt(i_cent_onoff_w);
FOV_cent_hom = FOV_on_ds_hom(i_cent_onoff_h);
FOV_id_cent_wt  = arrayfun(@(f) sprintf('wt_%d', f), FOV_cent_wt(:), 'UniformOutput', false);
FOV_id_cent_hom = arrayfun(@(f) sprintf('hom_%d', f), FOV_cent_hom(:), 'UniformOutput', false);
tbl_cent = table(...
    [onoff_wt_vals(:); onoff_hom_vals(:)], ...
    [repmat({'wt'}, numel(onoff_wt_vals), 1); repmat({'hom'}, numel(onoff_hom_vals), 1)], ...
    [FOV_id_cent_wt; FOV_id_cent_hom], ...
    'VariableNames', {'CenterSize', 'Genotype', 'FOV_id'});
tbl_cent.FOV_id = categorical(tbl_cent.FOV_id);
lme_cent = fitlme(tbl_cent, 'CenterSize ~ Genotype + (1|FOV_id)');
disp('Mixed-effect model (ON-OFF): Center size ~ Genotype + (1|FOV_id)');
disp(lme_cent);
% Optional: Mann-Whitney for comparison
[p_onoff, h_onoff, stats_onoff] = ranksum(onoff_wt_vals, onoff_hom_vals);
n1 = numel(onoff_wt_vals);
n2 = numel(onoff_hom_vals);
if isfield(stats_onoff,'ranksum')
    W  = stats_onoff.ranksum;
    U1 = W - n1*(n1+1)/2;
    r_rb_onoff = 2*U1/(n1*n2) - 1;
else
    r_rb_onoff = NaN;
end
fprintf('ON-OFF per-cell ranksum: p=%.3g | rank-biserial r=%.3f | nWT=%d nHOM=%d\n', ...
    p_onoff, r_rb_onoff, n1, n2);

p_cent_gaba = signed_rank(onoff_gb_vals, onoff_ga_vals);
fprintf('WT gabazine centre size paired signrank (n=%d): before %.4f  after %.4f  p=%.3g\n', ...
    numel(onoff_gb_vals), mean(onoff_gb_vals, 'omitnan'), mean(onoff_ga_vals, 'omitnan'), p_cent_gaba);

%% Surround/centre ratio based on gaussian mask

% ratios for the same cells you kept for centre-size (i_cent_onoff_*)
sur_wt_vals  = ratio_wt(i_cent_onoff_w);
sur_hom_vals = ratio_hom(i_cent_onoff_h);

plot_scatter_groups({sur_wt_vals, sur_hom_vals, sur_gb_vals, sur_ga_vals}, ...
    group_cols, group_labels, 'surround/center ratio (gaussian mask)', ...
    'Surround/centre ratio for ON-OFF DS cells');

% histogram for surround/centre ratio
plot_histogram_comparison(sur_wt_vals, sur_hom_vals, [], ...
    'surround/center ratio (gaussian mask)', 0.01);

% Linear mixed-effect model: SurrCentRatio ~ Genotype + (1|FOV_id)
FOV_sur_wt  = FOV_on_ds_wt(i_cent_onoff_w);
FOV_sur_hom = FOV_on_ds_hom(i_cent_onoff_h);

FOV_id_sur_wt  = arrayfun(@(f) sprintf('wt_%d',  f), FOV_sur_wt(:),  'UniformOutput', false);
FOV_id_sur_hom = arrayfun(@(f) sprintf('hom_%d', f), FOV_sur_hom(:), 'UniformOutput', false);

tbl_sur = table(...
    [sur_wt_vals(:);  sur_hom_vals(:)], ...
    [repmat({'wt'},  numel(sur_wt_vals),  1); ...
     repmat({'hom'}, numel(sur_hom_vals), 1)], ...
    [FOV_id_sur_wt; FOV_id_sur_hom], ...
    'VariableNames', {'SurrCentRatio', 'Genotype', 'FOV_id'});

tbl_sur.FOV_id = categorical(tbl_sur.FOV_id);

lme_sur = fitlme(tbl_sur, 'SurrCentRatio ~ Genotype + (1|FOV_id)');
disp('Mixed-effect model (ON-OFF): SurrCentRatio ~ Genotype + (1|FOV_id)');
disp(lme_sur);

p_sur_gaba = signed_rank(sur_gb_vals, sur_ga_vals);
fprintf('WT gabazine surround/centre paired signrank (n=%d): before %.3f  after %.3f  p=%.3g\n', ...
    numel(sur_gb_vals), mean(sur_gb_vals, 'omitnan'), mean(sur_ga_vals, 'omitnan'), p_sur_gaba);


%% Spatial RF profile: ND and PD surround assymetry.

%%%%% From HERE work on the spatial RF profile:

[norm_shift_project_wt, idx_valid_wt, wt_project] = prepare_shifted_profiles(wt_aligned, sur_wt_vals);
[norm_shift_project_hom, idx_valid_hom, hom_project] = prepare_shifted_profiles(hom_aligned, sur_hom_vals);
if has_gaba
    [norm_shift_project_gb, idx_valid_gb, gb_project] = prepare_shifted_profiles(gb_aligned, sur_gb_vals);
    [norm_shift_project_ga, idx_valid_ga, ga_project] = prepare_shifted_profiles(ga_aligned, sur_ga_vals);
else
    norm_shift_project_gb = zeros(size(norm_shift_project_wt, 1), 0);
    norm_shift_project_ga = zeros(size(norm_shift_project_wt, 1), 0);
    idx_valid_gb = [];
    idx_valid_ga = [];
    gb_project = [];
    ga_project = [];
end


% Plot average projection
figure
hold on
plot(mean(norm_shift_project_wt, 2), 'Color', col_wt, 'LineWidth', 2)
plot(mean(norm_shift_project_hom, 2), 'Color', col_hom, 'LineWidth', 2)
if ~isempty(norm_shift_project_gb)
    plot(mean(norm_shift_project_gb, 2), 'Color', col_gb, 'LineWidth', 2)
end
if ~isempty(norm_shift_project_ga)
    plot(mean(norm_shift_project_ga, 2), 'Color', col_ga, 'LineWidth', 2)
end
title('average - centered')
legend(group_labels, 'Location', 'best');
legend('boxoff');

xlabel('x');
ylabel('Mean Normalized Intensity');

% Customize axes
xlim([0,101])
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

%set(gca, 'YDir','reverse')

% Compute 95th percentile for surround intensity
idx_as = 50;
pcl_null = prctile(norm_shift_project_wt(20:idx_as,:),95); %exclude far noise
pcl_pref = prctile(norm_shift_project_wt(idx_as:80,:),95); %exclude far noise
asymmetry_idx_wt = (pcl_pref-pcl_null)./(pcl_pref+pcl_null);


pcl_null_h = prctile(norm_shift_project_hom(20:idx_as,:),95);
pcl_pref_h = prctile(norm_shift_project_hom(idx_as:80,:),95);
asymmetry_idx_hom = (pcl_pref_h-pcl_null_h)./(pcl_pref_h+pcl_null_h);

if ~isempty(norm_shift_project_gb)
    pcl_null_gb = prctile(norm_shift_project_gb(20:idx_as,:), 95);
    pcl_pref_gb = prctile(norm_shift_project_gb(idx_as:80,:), 95);
    asymmetry_idx_gb = (pcl_pref_gb - pcl_null_gb) ./ (pcl_pref_gb + pcl_null_gb);
else
    pcl_null_gb = [];
    pcl_pref_gb = [];
    asymmetry_idx_gb = [];
end
if ~isempty(norm_shift_project_ga)
    pcl_null_ga = prctile(norm_shift_project_ga(20:idx_as,:), 95);
    pcl_pref_ga = prctile(norm_shift_project_ga(idx_as:80,:), 95);
    asymmetry_idx_ga = (pcl_pref_ga - pcl_null_ga) ./ (pcl_pref_ga + pcl_null_ga);
else
    pcl_null_ga = [];
    pcl_pref_ga = [];
    asymmetry_idx_ga = [];
end


figure; hold on;
plot_pdnd_group(pcl_null, pcl_pref, col_wt);
plot_pdnd_group(pcl_null_h, pcl_pref_h, col_hom);
plot_pdnd_group(pcl_null_gb, pcl_pref_gb, col_gb);
plot_pdnd_group(pcl_null_ga, pcl_pref_ga, col_ga);

plot([-0.5 2.5], [-0.5 2.5], 'k--', 'LineWidth', 2);

xlabel('ND surround intensity');
ylabel('PD surround intensity');

axis([-0.5 2 -0.5 2])
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

title('PD vs ND surround intensity (ON-OFF DS)');
legend(group_labels, 'Location', 'best');
legend('boxoff');
hold off;

%% comparing distributions
% boxplot of the asymmetry index:
Y = [asymmetry_idx_wt(:); asymmetry_idx_hom(:); asymmetry_idx_gb(:); asymmetry_idx_ga(:)];
G = [repmat({'WT'},  numel(asymmetry_idx_wt),  1); ...
     repmat({'HOM'}, numel(asymmetry_idx_hom), 1); ...
     repmat({'WT before'}, numel(asymmetry_idx_gb), 1); ...
     repmat({'WT after'}, numel(asymmetry_idx_ga), 1)];
order_asymm = group_labels(ismember(group_labels, unique(G)));

figure;
bh = boxplot(Y, G, 'BoxStyle', 'outline', 'Colors', 'k', 'Widths', 0.6, 'Symbol', '', ...
    'GroupOrder', order_asymm);
hold on
set(gca,'FontSize',16);
set(bh,'LineWidth', 2);
ylabel('asymmetry idx')

ylim([-3  3])
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;

p_asymm_gaba = signed_rank(asymmetry_idx_gb, asymmetry_idx_ga);
fprintf('WT gabazine asymmetry paired signrank (n before=%d n after=%d): p=%.3g\n', ...
    numel(asymmetry_idx_gb), numel(asymmetry_idx_ga), p_asymm_gaba);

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

if has_gaba && ~isempty(idx_valid_gb) && ~isempty(idx_valid_ga)
    [common_g, ib, ia] = intersect(idx_valid_gb(:), idx_valid_ga(:), 'stable');
    if ~isempty(common_g)
        p_nd_gaba = signed_rank(pcl_null_gb(ib), pcl_null_ga(ia));
        p_pd_gaba = signed_rank(pcl_pref_gb(ib), pcl_pref_ga(ia));
        fprintf(['WT gabazine PD/ND paired signrank (n=%d): ND p=%.3g  PD p=%.3g | ' ...
            'ND before %.3f after %.3f | PD before %.3f after %.3f\n'], ...
            numel(common_g), p_nd_gaba, p_pd_gaba, ...
            mean(pcl_null_gb(ib), 'omitnan'), mean(pcl_null_ga(ia), 'omitnan'), ...
            mean(pcl_pref_gb(ib), 'omitnan'), mean(pcl_pref_ga(ia), 'omitnan'));
    end
end

%% Supl.
plot_profile_heatmap(norm_shift_project_wt, 'WT shifted profiles');
plot_profile_heatmap(norm_shift_project_hom, 'HOM shifted profiles');
plot_profile_heatmap(norm_shift_project_gb, 'WT before gabazine shifted profiles');
plot_profile_heatmap(norm_shift_project_ga, 'WT after gabazine shifted profiles');

% Suggestion, add statistics on the curve as in the case of the psth

%% Plot sorted by surround strength
plot_sorted_project_heatmap(wt_project, sur_wt_vals, 'WT profiles sorted by surround');
plot_sorted_project_heatmap(hom_project, sur_hom_vals, 'HOM profiles sorted by surround');
if has_gaba
    plot_sorted_project_heatmap(gb_project, gaba.ratio_b, 'WT before gabazine profiles sorted by surround');
    plot_sorted_project_heatmap(ga_project, gaba.ratio_a, 'WT after gabazine profiles sorted by surround');
end


%% ===================== local functions =====================

function pairs = discover_gabazine_pairs(root, skip_tokens)
    matches = dir(fullfile(root, '**', 'roi_match_*.mat'));
    pairs = struct('label', {}, 'genotype', {}, 'folder', {}, ...
        'path_match', {}, 'path_b', {}, 'path_a', {}, ...
        'stamp_b', {}, 'stamp_a', {});
    for i = 1:numel(matches)
        folder = matches(i).folder;
        if should_skip_path(folder, skip_tokens)
            fprintf('Skip (bad/not-good folder): %s\n', folder);
            continue;
        end
        tok = regexp(matches(i).name, 'roi_match_(\d{8})_(\d{6})_(\d{6})\.mat', 'tokens', 'once');
        if isempty(tok)
            warning('Could not parse stamps from %s', matches(i).name);
            continue;
        end
        stamp_b = sprintf('%s-%s', tok{1}, tok{2});
        stamp_a = sprintf('%s-%s', tok{1}, tok{3});
        grouped = fullfile(folder, 'grouped_fov');
        path_b = fullfile(grouped, sprintf('gabazine_fov_%s.mat', stamp_b));
        path_a = fullfile(grouped, sprintf('gabazine_fov_%s.mat', stamp_a));
        if ~exist(path_b, 'file') || ~exist(path_a, 'file')
            fprintf('Skip (missing grouped_fov): %s\n', folder);
            continue;
        end
        [label, genotype] = fov_label_from_path(folder, root);
        pairs(end + 1) = struct( ... %#ok<AGROW>
            'label', label, 'genotype', genotype, 'folder', folder, ...
            'path_match', fullfile(folder, matches(i).name), ...
            'path_b', path_b, 'path_a', path_a, ...
            'stamp_b', stamp_b, 'stamp_a', stamp_a);
    end
end

function tf = should_skip_path(folder, tokens)
    tf = false;
    f = lower(folder);
    for k = 1:numel(tokens)
        if contains(f, lower(tokens{k}))
            tf = true;
            return;
        end
    end
end

function [label, genotype] = fov_label_from_path(folder, root)
    rel = strrep(folder, root, '');
    rel = strrep(rel, filesep, '/');
    rel = regexprep(rel, '^/+', '');
    if contains(lower(rel), '/ko/') || startsWith(lower(rel), 'ko/') || strcmpi(rel, 'ko')
        genotype = 'KO';
    elseif contains(lower(rel), '/wt/') || startsWith(lower(rel), 'wt/') || strcmpi(rel, 'wt')
        genotype = 'WT';
    else
        genotype = 'NA';
    end
    parts = strsplit(rel, '/');
    retina = parts{end};
    if isempty(retina)
        retina = 'FOV';
    end
    label = strtrim(sprintf('%s %s', genotype, retina));
end

function gaba = collect_wt_gabazine_onoff(pairs, DSI_thr, DSp_thr, SNR_thr, target_xy)
    gaba = struct( ...
        'spatial_b', zeros([target_xy, 0]), ...
        'spatial_a', zeros([target_xy, 0]), ...
        'theta_b', zeros(0, 1), ...
        'cent_px_b', zeros(0, 1), ...
        'cent_px_a', zeros(0, 1), ...
        'ratio_b', zeros(0, 1), ...
        'ratio_a', zeros(0, 1), ...
        'fov_id', zeros(0, 1), ...
        'cell_id', zeros(0, 1));
    if isempty(pairs)
        return;
    end

    spatial_b = {};
    spatial_a = {};
    theta_b = [];
    cent_px_b = [];
    cent_px_a = [];
    ratio_b = [];
    ratio_a = [];
    fov_id = [];
    n_keep = 0;

    for i = 1:numel(pairs)
        P = pairs(i);
        fprintf('\n=== %s | %s -> %s ===\n', P.label, P.stamp_b, P.stamp_a);
        try
            [idx_b, idx_a, cells_b, cells_a] = match_gabazine_pair(P);
        catch ME
            warning('Skipping %s: %s', P.label, ME.message);
            continue;
        end
        n_matched = numel(idx_b);
        ds_mask = false(n_matched, 1);
        for k = 1:n_matched
            ds_mask(k) = cell_is_ds(cells_b(idx_b(k)), DSI_thr, DSp_thr);
        end
        idx_b_ds = idx_b(ds_mask);
        idx_a_ds = idx_a(ds_mask);
        n_ds = numel(idx_b_ds);
        if n_ds == 0
            fprintf('  matched=%d  DS-before=0\n', n_matched);
            continue;
        end

        snr_b = zeros(n_ds, 1);
        snr_a = zeros(n_ds, 1);
        for k = 1:n_ds
            snr_b(k) = cell_snr(cells_b(idx_b_ds(k)));
            snr_a(k) = cell_snr(cells_a(idx_a_ds(k)));
        end
        good_snr = snr_b > SNR_thr & snr_a > SNR_thr;
        idx_b_ds = idx_b_ds(good_snr);
        idx_a_ds = idx_a_ds(good_snr);
        n_snr = numel(idx_b_ds);

        onoff = false(n_snr, 1);
        for k = 1:n_snr
            onoff(k) = cell_is_onoff(cells_b(idx_b_ds(k)));
        end
        idx_b_ds = idx_b_ds(onoff);
        idx_a_ds = idx_a_ds(onoff);
        n_onoff = numel(idx_b_ds);
        fprintf('  matched=%d  DS-before=%d  SNR both=%d  ON-OFF=%d\n', ...
            n_matched, n_ds, n_snr, n_onoff);

        for k = 1:n_onoff
            cb = cells_b(idx_b_ds(k));
            ca = cells_a(idx_a_ds(k));
            sb = cell_spatial(cb);
            sa = cell_spatial(ca);
            if isempty(sb) || isempty(sa)
                continue;
            end
            [cpx_b, r_b] = cell_cent_ratio(cb);
            [cpx_a, r_a] = cell_cent_ratio(ca);
            th = cell_theta(cb);
            if ~(isfinite(cpx_b) && isfinite(cpx_a) && isfinite(th))
                continue;
            end
            n_keep = n_keep + 1;
            spatial_b{n_keep} = sb; %#ok<AGROW>
            spatial_a{n_keep} = sa; %#ok<AGROW>
            theta_b(n_keep, 1) = th; %#ok<AGROW>
            cent_px_b(n_keep, 1) = cpx_b; %#ok<AGROW>
            cent_px_a(n_keep, 1) = cpx_a; %#ok<AGROW>
            ratio_b(n_keep, 1) = r_b; %#ok<AGROW>
            ratio_a(n_keep, 1) = r_a; %#ok<AGROW>
            fov_id(n_keep, 1) = i; %#ok<AGROW>
        end
    end

    if n_keep == 0
        return;
    end
    gaba.spatial_b = stack_resize_spatial(spatial_b, target_xy);
    gaba.spatial_a = stack_resize_spatial(spatial_a, target_xy);
    gaba.theta_b = theta_b;
    gaba.cent_px_b = cent_px_b;
    gaba.cent_px_a = cent_px_a;
    gaba.ratio_b = ratio_b;
    gaba.ratio_a = ratio_a;
    gaba.fov_id = fov_id;
    gaba.cell_id = (1:n_keep)';
end

function [idx_b, idx_a, cells_b, cells_a] = match_gabazine_pair(P)
    S_b = load(P.path_b);
    S_a = load(P.path_a);
    roi_map = load(P.path_match);
    fov_b = unwrap_fov(S_b);
    fov_a = unwrap_fov(S_a);
    cells_b = fov_b.cells(:);
    cells_a = fov_a.cells(:);

    map_mat = get_roi_map(roi_map);
    rank_b = map_mat(:, 1);
    rank_a = map_mat(:, 2);
    is_b = load_iscell_ids(fov_b);
    is_a = load_iscell_ids(fov_a);
    idx_b = remap_roimatch_ids(rank_b, is_b, numel(cells_b), [P.label ' before']);
    idx_a = remap_roimatch_ids(rank_a, is_a, numel(cells_a), [P.label ' after']);
    valid_map = idx_b > 0 & idx_a > 0 & isfinite(idx_b) & isfinite(idx_a) ...
        & idx_b <= numel(cells_b) & idx_a <= numel(cells_a);
    idx_b = idx_b(valid_map);
    idx_a = idx_a(valid_map);
    if isempty(idx_b)
        error('No valid matched ROI pairs.');
    end
end

function fov = unwrap_fov(S)
    if isfield(S, 'fov_data')
        fov = S.fov_data;
    else
        fn = fieldnames(S);
        fov = S.(fn{1});
    end
    if ~isfield(fov, 'cells')
        error('Loaded file has no fov_data.cells — re-run get_data_gabazine.m');
    end
end

function map_mat = get_roi_map(S)
    if isfield(S, 'roiMatchData') && isfield(S.roiMatchData, 'allSessionMapping')
        map_mat = S.roiMatchData.allSessionMapping;
    elseif isfield(S, 'allSessionMapping')
        map_mat = S.allSessionMapping;
    else
        error('ROI match file has no allSessionMapping');
    end
end

function ids = load_iscell_ids(fov)
    ids = [];
    flag = [];
    if isfield(fov, 'iscell') && ~isempty(fov.iscell)
        flag = fov.iscell;
    elseif isfield(fov, 'path_ds') && ~isempty(fov.path_ds) && exist(fov.path_ds, 'file')
        S = load(fov.path_ds);
        ds = [];
        if isfield(S, 'ds')
            ds = S.ds;
        else
            fn = fieldnames(S);
            if numel(fn) == 1
                ds = S.(fn{1});
            end
        end
        if isstruct(ds) && isfield(ds, 'iscell')
            flag = ds.iscell;
        end
    end
    if isempty(flag)
        return;
    end
    if size(flag, 2) > 1
        flag = flag(:, 1);
    end
    ids = find(flag == 1);
end

function idx = remap_roimatch_ids(rank, iscell_ids, n_cells, label)
    rank = double(rank(:));
    if isempty(iscell_ids)
        warning('%s: no iscell flags found — using ROIMatch IDs as full ROI indices', label);
        idx = rank;
        return;
    end
    n_iscell = numel(iscell_ids);
    if n_iscell == n_cells
        idx = rank;
        return;
    end
    idx = nan(size(rank));
    ok = rank >= 1 & rank <= n_iscell & isfinite(rank);
    idx(ok) = iscell_ids(rank(ok));
end

function tf = cell_is_ds(c, dsi_thr, dsp_thr)
    tf = false;
    if isfield(c, 'DSI') && isfield(c, 'DSp') && ~isempty(c.DSI) && ~isempty(c.DSp)
        tf = c.DSp < dsp_thr & c.DSI > dsi_thr & isfinite(c.DSI) & isfinite(c.DSp);
    end
end

function tf = cell_is_onoff(c)
    tf = false;
    n_dir = 8;
    y = [];
    if isfield(c, 'bar_cell_activity') && ~isempty(c.bar_cell_activity)
        y = double(c.bar_cell_activity(:))';
    end
    if ~isempty(y) && mod(numel(y), n_dir) == 0
        trlen = numel(y) / n_dir;
        tri = reshape(y, trlen, n_dir);
        pd = 1;
        if isfield(c, 'bar_response') && numel(c.bar_response) == n_dir
            [~, pd] = max(c.bar_response(:));
        else
            [~, pd] = max(max(tri, [], 1));
        end
        tr = movmedian(tri(:, pd), 3);
        min_dist = max(10, round(trlen / 10));
        try
            [pks, locs] = findpeaks(tr, 'MinPeakHeight', mean(tr), ...
                'MinPeakDistance', min_dist, 'NPeaks', 2);
        catch
            pks = [];
            locs = [];
        end
        if numel(pks) >= 2 && (max(locs) - min(locs)) >= min_dist
            tf = true;
            return;
        end
    end

    if isfield(c, 'bar_dff') && ~isempty(c.bar_dff)
        dff = double(c.bar_dff);
        if ndims(dff) == 3
            avg = squeeze(mean(dff, 1));
        else
            avg = squeeze(dff);
        end
        if size(avg, 1) ~= n_dir && size(avg, 2) == n_dir
            avg = avg';
        end
        if size(avg, 1) == n_dir
            pd = 1;
            if isfield(c, 'bar_response') && numel(c.bar_response) == n_dir
                [~, pd] = max(c.bar_response(:));
            else
                [~, pd] = max(max(avg, [], 2));
            end
            tr = movmedian(avg(pd, :)', 3);
            min_dist = max(10, round(numel(tr) / 10));
            try
                [pks, locs] = findpeaks(tr, 'MinPeakHeight', mean(tr), ...
                    'MinPeakDistance', min_dist, 'NPeaks', 2);
            catch
                pks = [];
                locs = [];
            end
            if numel(pks) >= 2 && (max(locs) - min(locs)) >= min_dist
                tf = true;
                return;
            end
        end
    end

    if isfield(c, 'chirp_data_avg') && ~isempty(c.chirp_data_avg)
        ch = double(c.chirp_data_avg(:));
        n = numel(ch);
        if n >= 20
            n1 = max(1, round(0.25 * n));
            n2 = min(n, max(n1 + 1, round(0.55 * n)));
            thr = 0.2 * max(abs(ch));
            tf = max(ch(1:n1)) > thr && max(ch(n2:end)) > thr;
        end
    end
end

function snr = cell_snr(c)
    snr = 0;
    if isfield(c, 'snr') && ~isempty(c.snr) && isfinite(c.snr)
        snr = c.snr;
        return;
    end
    g = [];
    if isfield(c, 'gaussian_props') && ~isempty(c.gaussian_props)
        g = c.gaussian_props;
    end
    if ~isempty(g) && isfield(g, 'peak2noise_log') && ~isempty(g.peak2noise_log)
        snr = g.peak2noise_log;
        return;
    end
    if ~isempty(g) && isfield(g, 'peak2noise') && ~isempty(g.peak2noise)
        snr = 10 * log10(max(double(g.peak2noise), eps));
    end
end

function srf = cell_spatial(c)
    srf = [];
    if isfield(c, 'split_rf') && ~isempty(c.split_rf)
        sr = c.split_rf;
        if iscell(sr)
            sr = sr{1};
        end
        if isstruct(sr) && isfield(sr, 'spatial') && ~isempty(sr.spatial)
            srf = sr.spatial;
            return;
        end
    end
    if isfield(c, 'gaussian_props') && ~isempty(c.gaussian_props) ...
            && isfield(c.gaussian_props, 'RFaroundpeak') ...
            && ~isempty(c.gaussian_props.RFaroundpeak)
        srf = c.gaussian_props.RFaroundpeak;
    end
end

function theta = cell_theta(c)
    theta = NaN;
    if isfield(c, 'vecTheta') && ~isempty(c.vecTheta) && isfinite(c.vecTheta)
        theta = c.vecTheta;
    elseif isfield(c, 'PDs') && ~isempty(c.PDs) && isfinite(c.PDs)
        theta = c.PDs;
    end
end

function [cent_px, ratio] = cell_cent_ratio(c)
    cent_px = NaN;
    ratio = NaN;
    g = [];
    if isfield(c, 'gaussian_props') && ~isempty(c.gaussian_props)
        g = c.gaussian_props;
    end
    if isempty(g)
        return;
    end
    cm = [];
    if isfield(g, 'center_mask') && ~isempty(g.center_mask)
        cm = logical(g.center_mask);
    end
    sm = [];
    if isfield(g, 'surround_mask') && ~isempty(g.surround_mask)
        sm = logical(g.surround_mask);
    end
    rf = [];
    if isfield(g, 'RFaroundpeak') && ~isempty(g.RFaroundpeak)
        rf = g.RFaroundpeak;
    end
    if isempty(cm) || ~any(cm(:))
        if ~isempty(rf)
            cm = center_mask_from_spatial(rf);
        else
            return;
        end
    end
    cent_px = nnz(cm);
    if isempty(rf) || isempty(sm)
        return;
    end
    if ~isequal(size(cm), size(rf))
        cm = imresize(cm, size(rf), 'nearest');
    end
    if ~isequal(size(sm), size(rf))
        sm = imresize(sm, size(rf), 'nearest');
    end
    centStrength = abs(sum(rf(cm), 'all'));
    surrStrength = abs(sum(rf(sm), 'all'));
    ratio = surrStrength / max(centStrength, eps);
end

function m = center_mask_from_spatial(srf)
    s = srf;
    s(~isfinite(s)) = 0;
    [peak, idxp] = max(abs(s(:)));
    if ~(peak > 0)
        m = false(size(srf));
        return;
    end
    polarity = sign(s(idxp));
    m = (polarity * s) >= (0.5 * peak);
    if exist('bwconncomp', 'file') ~= 2
        return;
    end
    cc = bwconncomp(m);
    if cc.NumObjects <= 1
        return;
    end
    num = cellfun(@numel, cc.PixelIdxList);
    [~, imax] = max(num);
    m = false(size(m));
    m(cc.PixelIdxList{imax}) = true;
end

function spatial = stack_resize_spatial(maps, target_xy)
    n = numel(maps);
    spatial = nan([target_xy, n]);
    for k = 1:n
        srf = maps{k};
        if isempty(srf)
            continue;
        end
        if ~isequal(size(srf), target_xy)
            srf = imresize(srf, target_xy);
        end
        spatial(:, :, k) = srf;
    end
end

function [norm_shift, idx_valid, project] = prepare_shifted_profiles(aligned, sur_vals)
    project = squeeze(mean(aligned, 1));
    if isvector(project)
        project = project(:);
    end
    n_t = size(project, 1);
    n_c = size(project, 2);
    idx_valid = [];
    denoised = zeros(n_t, 0);
    c = 0;
    for i = 1:n_c
        [~, I] = min(project(:, i));
        if I > 35 && I < 65
            c = c + 1;
            denoised(:, c) = project(:, i); %#ok<AGROW>
            idx_valid(c) = i; %#ok<AGROW>
        end
    end
    if c == 0
        norm_shift = zeros(n_t, 0);
        return;
    end
    norm_p = -denoised ./ repmat(min(denoised, [], 1), [n_t 1]);
    shift_p = zeros(size(norm_p));
    mid = 50;
    for i = 1:size(norm_p, 2)
        [~, I] = min(norm_p(:, i));
        shift_p(:, i) = circshift(norm_p(:, i), mid - I);
    end
    norm_shift = -shift_p ./ repmat(min(shift_p, [], 1), [n_t 1]);
    if isempty(sur_vals) || isempty(norm_shift)
        return;
    end
    idx_as = 50;
    nd_lo = min(20, n_t);
    nd_hi = min(idx_as, n_t);
    pd_lo = min(idx_as, n_t);
    pd_hi = min(80, n_t);
    nd_max = max(norm_shift(nd_lo:nd_hi, :), [], 1);
    pd_max = max(norm_shift(pd_lo:pd_hi, :), [], 1);
    sur_cap = max(sur_vals(:));
    if ~isfinite(sur_cap)
        return;
    end
    remove = find(nd_max > sur_cap | pd_max > sur_cap);
    norm_shift(:, remove) = [];
    idx_valid(remove) = [];
end

function plot_scatter_groups(vals, cols, labels, ylab, ttl)
    figure; hold on;
    jitter_strength = 0.08;
    for g = 1:numel(vals)
        y = vals{g}(:);
        y = y(isfinite(y));
        x = g + randn(size(y)) * jitter_strength;
        scatter(x, y, 35, 'filled', 'MarkerFaceAlpha', 0.6, ...
            'MarkerFaceColor', cols{g}, 'MarkerEdgeColor', cols{g});
        if ~isempty(y)
            m = mean(y, 'omitnan');
            plot([g - 0.3, g + 0.3], [m m], '-', 'Color', cols{g}, 'LineWidth', 4);
        end
    end
    xlim([0.5 numel(vals) + 0.5]);
    set(gca, 'XTick', 1:numel(vals), 'XTickLabel', labels);
    ylabel(ylab);
    title(ttl);
    ax = gca;
    ax.FontSize = 20;
    ax.Box = 'off';
    ax.LineWidth = 2;
    hold off;
end

function plot_pdnd_group(pcl_null, pcl_pref, col)
    if isempty(pcl_null) || isempty(pcl_pref)
        return;
    end
    scatter(pcl_null, pcl_pref, 25, col, 'filled', ...
        'MarkerFaceAlpha', 0.25, 'MarkerEdgeAlpha', 0.25);
    mu_n = mean(pcl_null, 'omitnan');
    mu_p = mean(pcl_pref, 'omitnan');
    sd_n = std(pcl_null, 'omitnan');
    sd_p = std(pcl_pref, 'omitnan');
    plot(mu_n, mu_p, 'o', 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 8);
    plot([mu_n - sd_n, mu_n + sd_n], [mu_p, mu_p], 'Color', col, 'LineWidth', 2);
    plot([mu_n, mu_n], [mu_p - sd_p, mu_p + sd_p], 'Color', col, 'LineWidth', 2);
end

function plot_profile_heatmap(M, ttl)
    if isempty(M)
        return;
    end
    figure('Name', ttl);
    imagesc(M');
    colormap(flipud(othercolor('RdBu7')));
    clim([-1.3 1.3]);
    title(ttl);
end

function plot_sorted_project_heatmap(project, sur_vals, ttl)
    if isempty(project)
        return;
    end
    n = size(project, 2);
    if numel(sur_vals) >= n
        [~, idx_sort] = sort(sur_vals(1:n));
    else
        idx_sort = 1:n;
    end
    figure('Name', ttl);
    imagesc(project(:, idx_sort)');
    colormap(flipud(othercolor('RdBu7')));
    clim([-1.3 1.3]);
    title(ttl);
end

function p = signed_rank(a, b)
    p = NaN;
    if isempty(a) || isempty(b)
        return;
    end
    n = min(numel(a), numel(b));
    a = a(1:n);
    b = b(1:n);
    ok = isfinite(a) & isfinite(b);
    a = a(ok);
    b = b(ok);
    if numel(a) >= 2 && exist('signrank', 'file') == 2
        p = signrank(a, b);
    end
end
