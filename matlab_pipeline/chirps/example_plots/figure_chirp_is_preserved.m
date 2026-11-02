%% 

clear;
load('<DATA_ROOT>/chirp_data_wt_hom_igLON5.mat');

%info about retina
wt_id_retina = [2,3,1,3,3,2,1];
wt_id_mut = [1,1,3,3,3,3,2,1,2,2,3];


%% panel A: all responses chirp

% wt 
sel_idx_wt = chirps_data.sel_idx_wt;
group_idx_wt = chirps_data.group_idx_wt;
chirps_wt = chirps_data.chirps_avg_wt(:,sel_idx_wt)';

display_cluster_activity(group_idx_wt,chirps_wt)
% ax = findall(gcf, 'Type', 'axes');
% set(ax, 'XTick', [], 'YTick', [], 'XColor', 'none', 'YColor', 'none')

% hom
sel_idx_hom = chirps_data.sel_idx_hom;
group_idx_hom = chirps_data.group_idx_hom;
chirps_hom = chirps_data.chirps_avg_mut(:,sel_idx_hom)';


display_cluster_activity(group_idx_hom,chirps_hom)
% ax = findall(gcf, 'Type', 'axes');
% set(ax, 'XTick', [], 'YTick', [], 'XColor', 'none', 'YColor', 'none')

%% figure A subsampling to have the same number of entries

nNeu_wt = size(chirps_wt,1);
nNeu_mut = size(chirps_hom,1);
min_neu = (min([nNeu_wt nNeu_mut]));

idx_rnd_wt = randperm(nNeu_wt,min_neu);
idx_rnd_mut = randperm(nNeu_mut,min_neu);

% wt
display_cluster_activity(group_idx_wt(idx_rnd_wt,:),chirps_wt(idx_rnd_wt,:))

% hom
display_cluster_activity(group_idx_hom(idx_rnd_mut,:),chirps_hom(idx_rnd_mut,:))

%% panel B: chirp responses

unique_groups = unique(group_idx_wt);

% --- WT plots ---
figure('Position', [200, 300, 900, 500]);
tiledlayout('flow')
for ii = 1:numel(unique_groups)
    idx_grp_wt = group_idx_wt == unique_groups(ii);
    resp_grp_wt = chirps_wt(idx_grp_wt,:);

    nexttile
    plot(mean(resp_grp_wt,1), 'k', 'LineWidth', 3)
    hold on
    plot(mean(resp_grp_wt,1) + std(resp_grp_wt,1), 'Color', '#737373', 'LineWidth', 1)
    plot(mean(resp_grp_wt,1) - std(resp_grp_wt,1), 'Color', '#737373', 'LineWidth', 1)
    
    title(sprintf('Cluster %d', unique_groups(ii)))
    ax = gca;
    ax.FontSize = 15;
    ax.Box = 'off';
    ax.LineWidth = 2;
    ax.YColor = 'none'; 
     ax.XColor = 'none'; 
end

% --- HOM plots ---
figure('Position', [200, 300, 900, 500]);
tiledlayout('flow')
for ii = 1:numel(unique_groups)
    idx_grp_hom = group_idx_hom == unique_groups(ii);
    resp_grp_hom = chirps_hom(idx_grp_hom,:);

    nexttile
    plot(mean(resp_grp_hom,1), 'Color', '#900000', 'LineWidth', 3)
    hold on
    plot(mean(resp_grp_hom,1) + std(resp_grp_hom,1), 'Color', '#654949', 'LineWidth', 1)
    plot(mean(resp_grp_hom,1) - std(resp_grp_hom,1), 'Color', '#654949', 'LineWidth', 1)

    title(sprintf('Cluster %d', unique_groups(ii)))
    ax = gca;
    ax.FontSize = 15;
    ax.Box = 'off';
    ax.LineWidth = 2;
    ax.YColor = 'none'; 
    ax.XColor = 'none'; 
end

%% Panel c: average response of all cells wt and hom

if isfile('chirps/chirp_waveform.mat')
    load('chirp_waveform.mat'); % Load waveform
else
    disp('There is no waveform saved as chirps\chirp_waveform.mat. You can reconstruct the waveform by running the function reconstructChirp.m')
    
end


figure()

subplot(4,1,[1 2 3]);
stdshade(chirps_hom,0.3,'r')
hold on
stdshade(chirps_wt,0.3,'k')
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



%% Panel D; quantification  - % cells per fov
 
% wt
% Find unique values and their counts
[uniqueValues, ~, idx] = unique(group_idx_wt);
counts_wt = histcounts(idx, 1:length(uniqueValues)+1);
perc_wt = counts_wt ./ sum(counts_wt); 

% hom
[uniqueValues, ~, idx] = unique(group_idx_hom);
counts_hom = histcounts(idx, 1:length(uniqueValues)+1);
perc_hom = counts_hom ./ sum(counts_hom); 

figure() 
bh = bar([perc_wt' perc_hom']);
xlabel('Clusters')
ylabel('Percentages')
bh(1).FaceColor = 'k'; 
bh(2).FaceColor = 'r';
ax=gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;


%% Do same as panel D but have single recordings:

% information which FOV data comes from
idx_FOV_wt = chirps_data.idxs_FOV_wt(chirps_data.sel_idx_wt);
idx_FOV_hom = chirps_data.idxs_FOV_mut(chirps_data.sel_idx_hom);

clusters = 1:size(unique_groups,1); 
fovs_wt = unique(idx_FOV_wt);
fovs_hom = unique(idx_FOV_hom);

% WT: proportions per FOV
perc_wt_perFOV = nan(length(fovs_wt), length(clusters));
for f = 1:length(fovs_wt)
    fov_mask = idx_FOV_wt == fovs_wt(f);
    for c = clusters
        perc_wt_perFOV(f, c) = sum(group_idx_wt(fov_mask) == c) / sum(fov_mask);
    end
end

% HOM: proportions per FOV
perc_hom_perFOV = nan(length(fovs_hom), length(clusters));
for f = 1:length(fovs_hom)
    fov_mask = idx_FOV_hom == fovs_hom(f);
    for c = clusters
        perc_hom_perFOV(f, c) = sum(group_idx_hom(fov_mask) == c) / sum(fov_mask);
    end
end

pvals = nan(1, length(clusters));
for c = clusters
    pvals(c) = ranksum(perc_wt_perFOV(:, c), perc_hom_perFOV(:, c)); % Mann–Whitney
end

% Bonferroni correction
pvals_bonf = pvals * length(clusters);
pvals_bonf(pvals_bonf > 1) = 1; % cap at 1


figure('Position', [100, 200, 1000, 500]);
hold on;

offset = 0.2; % horizontal separation between WT and HOM points

for c = clusters
    % Plot individual points
    scatter(repmat(c - offset, size(perc_wt_perFOV, 1), 1), perc_wt_perFOV(:, c),  'k', 'filled');
    scatter(repmat(c + offset, size(perc_hom_perFOV, 1), 1), perc_hom_perFOV(:, c), 'filled','MarkerFaceColor','#900000');
    
    % Mean lines
    plot([c - offset - 0.2, c - offset + 0.2], ...
         [mean(perc_wt_perFOV(:, c)), mean(perc_wt_perFOV(:, c))],  'k', 'LineWidth', 4);
    plot([c + offset - 0.2, c + offset + 0.2], ...
         [mean(perc_hom_perFOV(:, c)), mean(perc_hom_perFOV(:, c))], 'Color','#900000', 'LineWidth', 4);
end

% Add statistics
y_max = max([perc_wt_perFOV(:); perc_hom_perFOV(:)]) + 0.05;
for c = clusters
    if pvals(c) < 0.001
        stars = '***';
    elseif pvals(c) < 0.01
        stars = '**';
    elseif pvals(c) < 0.05
        stars = '*';
    else
        stars = 'n.s.';
    end
    
    text(c, y_max, stars, 'HorizontalAlignment', 'center', 'FontSize', 14, 'FontWeight', 'bold');
end

xticks(1:1:14)
set(gca,'TickDir','out')
xlabel('Clusters');
ylabel('Proportion of cells');
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;


%% Same plot computed per retina

%--- Build mapping: each FOV -> retina ID, based on "FOVs per retina, in order"
% WT
retina_of_fov_wt = repelem(1:numel(wt_id_retina), wt_id_retina);  % length = total WT FOVs
if numel(retina_of_fov_wt) ~= numel(fovs_wt)
    error('WT mismatch: sum(wt_id_retina) = %d but number of WT FOVs found = %d', ...
        sum(wt_id_retina), numel(fovs_wt));
end

% HOM/MUT
retina_of_fov_hom = repelem(1:numel(wt_id_mut), wt_id_mut);       % length = total HOM FOVs
if numel(retina_of_fov_hom) ~= numel(fovs_hom)
    error('HOM mismatch: sum(wt_id_mut) = %d but number of HOM FOVs found = %d', ...
        sum(wt_id_mut), numel(fovs_hom));
end

nRet_wt  = numel(wt_id_retina);
nRet_hom = numel(wt_id_mut);

% --- Compute proportions per RETINA (pooling cells across FOVs in that retina)
perc_wt_perRET  = nan(nRet_wt,  length(clusters));
perc_hom_perRET = nan(nRet_hom, length(clusters));

% WT per retina
for r = 1:nRet_wt
    fovs_in_r = fovs_wt(retina_of_fov_wt == r);             % actual FOV IDs belonging to this retina
    cell_mask = ismember(idx_FOV_wt, fovs_in_r);            % cells from those FOVs
    denom = sum(cell_mask);
    for c = clusters
        perc_wt_perRET(r, c) = sum(group_idx_wt(cell_mask) == c) / denom;
    end
end

% HOM per retina
for r = 1:nRet_hom
    fovs_in_r = fovs_hom(retina_of_fov_hom == r);
    cell_mask = ismember(idx_FOV_hom, fovs_in_r);
    denom = sum(cell_mask);
    for c = clusters
        perc_hom_perRET(r, c) = sum(group_idx_hom(cell_mask) == c) / denom;
    end
end

% --- Stats: ranksum across retinas, per cluster
pvals = nan(1, length(clusters));
for c = clusters
    pvals(c) = ranksum(perc_wt_perRET(:, c), perc_hom_perRET(:, c));
end

% FDR correction
m = length(pvals);
[p_sorted, idx] = sort(pvals);

bh_thresh = (1:m)' / m * 0.05;
below = p_sorted <= bh_thresh;

pvals_fdr = ones(size(pvals));

if any(below)
    kmax = find(below, 1, 'last');
    cutoff = p_sorted(kmax);
    pvals_fdr(pvals <= cutoff) = pvals(pvals <= cutoff);
end

% --- Plot: each dot = one RETINA (horizontal layout)
figure('Position', [100, 200, 700, 800]);
hold on;

offset = 0.15;   % vertical separation between WT and HOM rows

for c = clusters
    % WT points (left row)
    scatter( ...
        perc_wt_perRET(:, c), ...
        repmat(c - offset, size(perc_wt_perRET, 1), 1), ...
        40, 'k', 'filled');

    % HOM points (right row)
    scatter( ...
        perc_hom_perRET(:, c), ...
        repmat(c + offset, size(perc_hom_perRET, 1), 1), ...
        40, 'filled', 'MarkerFaceColor', '#900000');

    % Mean lines (horizontal)
    plot( ...
        [mean(perc_wt_perRET(:, c)), mean(perc_wt_perRET(:, c))], ...
        [c - offset - 0.2, c - offset + 0.2], ...
        'k', 'LineWidth', 4);

    plot( ...
        [mean(perc_hom_perRET(:, c)), mean(perc_hom_perRET(:, c))], ...
        [c + offset - 0.2, c + offset + 0.2], ...
        'Color', '#900000', 'LineWidth', 4);
end

% --- Add statistics (Bonferroni or uncorrected)
use_fdr = true;    % set true for Bonferroni
p_for_stars = pvals;
if use_fdr
    p_for_stars = pvals_fdr;
end

x_max = max([perc_wt_perRET(:); perc_hom_perRET(:)]) + 0.05;

for c = clusters
    if p_for_stars(c) < 0.001
        stars = '***';
    elseif p_for_stars(c) < 0.01
        stars = '**';
    elseif p_for_stars(c) < 0.05
        stars = '*';
    else
        stars = 'n.s.';
    end

    text(x_max, c, stars, ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'middle', ...
        'FontSize', 14, 'FontWeight', 'bold');
end

% --- Axes formatting
yticks(clusters)
ylabel('Cluster ID')

xlabel('Proportion of cells per retina')
xlim([0 x_max + 0.05])

set(gca, 'TickDir', 'out')
ax = gca;
ax.FontSize = 18;
ax.Box = 'off';
ax.LineWidth = 2;
set(gca,'ydir','reverse')

%% 
% =========================
% Permutation test (retina-level) per cluster
% Tests: difference in mean proportion between genotypes
%%=========================

nPerm = 50000;              % increase for more stable p-values (e.g., 100000)
use_median = false;         % set true to test median difference instead of mean
rng(0);                     % reproducibility

% Combine all retinas into one matrix (retina x cluster)
allRET = [perc_wt_perRET; perc_hom_perRET];   % (nRet_total x nClusters)
nRet_total = size(allRET, 1);
nWT = size(perc_wt_perRET, 1);
nHOM = size(perc_hom_perRET, 1);

% Observed effect per cluster
if use_median
    obs = median(perc_hom_perRET, 1) - median(perc_wt_perRET, 1);   % 1 x nClusters
else
    obs = mean(perc_hom_perRET, 1) - mean(perc_wt_perRET, 1);       % 1 x nClusters
end

% Permutation null distribution: counts of |perm_effect| >= |obs|
count_extreme = zeros(1, length(clusters));

for i = 1:nPerm
    perm_idx = randperm(nRet_total);
    idxWT  = perm_idx(1:nWT);
    idxHOM = perm_idx(nWT+1:end);

    wt_perm  = allRET(idxWT, :);
    hom_perm = allRET(idxHOM, :);

    if use_median
        eff = median(hom_perm, 1) - median(wt_perm, 1);
    else
        eff = mean(hom_perm, 1) - mean(wt_perm, 1);
    end

    count_extreme = count_extreme + (abs(eff) >= abs(obs));
end

% Two-sided permutation p-values with +1 correction (avoids 0 p-values)
pvals_perm = (count_extreme + 1) / (nPerm + 1);

% BH-FDR adjustment (proper adjusted p-values, not just "cutoff" marking)
m = length(pvals_perm);
[p_sorted, sort_idx] = sort(pvals_perm);

p_adj_sorted = (m ./ (1:m)) .* p_sorted;                 % BH raw adjustment
p_adj_sorted = flipud(cummin(flipud(p_adj_sorted(:))));  % enforce monotonicity
p_adj_sorted(p_adj_sorted > 1) = 1;

pvals_perm_fdr = nan(size(pvals_perm));
pvals_perm_fdr(sort_idx) = p_adj_sorted;

% Optional: print quick summary
disp('--- Permutation test (retina-level) ---');
fprintf('nPerm=%d, statistic=%s difference\n', nPerm, ternary(use_median,'median','mean'));
for c = clusters
    fprintf('Cluster %d: obs=%.4f, pPerm=%.3g, pFDR=%.3g\n', ...
        c, obs(c), pvals_perm(c), pvals_perm_fdr(c));
end




%% =========================
% NEW STATS (retina-level binomial GLM using counts) + Bonferroni correction
% =========================

% 1) Compute retina-level counts: k_rc (# cells in cluster c) and N_r (total cells)
k_wt  = nan(nRet_wt,  length(clusters));
N_wt  = nan(nRet_wt,  1);
k_hom = nan(nRet_hom, length(clusters));
N_hom = nan(nRet_hom, 1);

% WT
for r = 1:nRet_wt
    fovs_in_r = fovs_wt(retina_of_fov_wt == r);
    cell_mask = ismember(idx_FOV_wt, fovs_in_r);
    N_wt(r)   = sum(cell_mask);

    for c = clusters
        k_wt(r,c) = sum(group_idx_wt(cell_mask) == c);
    end
end

% HOM
for r = 1:nRet_hom
    fovs_in_r = fovs_hom(retina_of_fov_hom == r);
    cell_mask = ismember(idx_FOV_hom, fovs_in_r);
    N_hom(r)  = sum(cell_mask);

    for c = clusters
        k_hom(r,c) = sum(group_idx_hom(cell_mask) == c);
    end
end

% Sanity checks (avoid division/model issues)
if any(N_wt == 0) || any(N_hom == 0)
    error('At least one retina has 0 cells after masking. Check FOV→retina mapping or selection masks.');
end

% 2) Binomial GLM per cluster: k ~ Binomial(N, p), logit(p) = b0 + b1*genotype
pvals_glm = nan(1, length(clusters));
beta_geno = nan(1, length(clusters));  % b1
OR_geno   = nan(1, length(clusters));  % exp(b1)

genotype = [zeros(nRet_wt,1); ones(nRet_hom,1)];  % 0=WT, 1=HOM

for c = clusters
    k = [k_wt(:,c); k_hom(:,c)];
    N = [N_wt;      N_hom];

    % Fit GLM
    [b, ~, stats] = glmfit(genotype, [k N], 'binomial', 'link', 'logit');

    beta_geno(c)  = b(2);
    OR_geno(c)    = exp(b(2));
    pvals_glm(c)  = stats.p(2);     % uncorrected p-value for genotype term
end

% 3) Bonferroni correction across clusters
m = length(clusters);                 % number of tests (e.g., 14)
pvals_bonf = pvals_glm * m;
pvals_bonf(pvals_bonf > 1) = 1;       % cap at 1
sig_bonf = pvals_bonf < 0.05;

% 4) Stars based on Bonferroni-corrected p-values
stars_glm_bonf = strings(1, length(clusters));
for c = clusters
    p = pvals_bonf(c);
    if p < 0.001
        stars_glm_bonf(c) = "***";
    elseif p < 0.01
        stars_glm_bonf(c) = "**";
    elseif p < 0.05
        stars_glm_bonf(c) = "*";
    else
        stars_glm_bonf(c) = "n.s.";
    end
end

% Optional: print quick summary
disp('--- Binomial GLM (retina-level) + Bonferroni ---');
fprintf('N retinas: WT=%d, HOM=%d; #clusters/tests=%d\n', nRet_wt, nRet_hom, m);
for c = clusters
    fprintf('Cluster %d: OR(HOM vs WT)=%.3f, p=%.3g, pBonf=%.3g, %s\n', ...
        c, OR_geno(c), pvals_glm(c), pvals_bonf(c), stars_glm_bonf(c));
end


%% =========================
% Binomial GLMM (cell-level): P(in cluster c) ~ Genotype + (1|Retina)
% Complements the retina-aggregated GLM above: cells from the same retina are
% not independent; a random intercept for retina models overdispersion / nesting.
% Wald p-values on fixed effects (same limitation as typical GLMM software).
% =========================

retina_id_wt = nan(size(group_idx_wt));
for r = 1:nRet_wt
    fovs_in_r = fovs_wt(retina_of_fov_wt == r);
    cell_mask = ismember(idx_FOV_wt, fovs_in_r);
    retina_id_wt(cell_mask) = r;
end

retina_id_hom = nan(size(group_idx_hom));
for r = 1:nRet_hom
    fovs_in_r = fovs_hom(retina_of_fov_hom == r);
    cell_mask = ismember(idx_FOV_hom, fovs_in_r);
    retina_id_hom(cell_mask) = nRet_wt + r;
end

if any(isnan(retina_id_wt)) || any(isnan(retina_id_hom))
    error('GLMM: some cells lack a retina ID; check FOV→retina mapping.');
end

n_wt = numel(group_idx_wt);
n_hom = numel(group_idx_hom);
nTrials_cell = ones(n_wt + n_hom, 1);
G_cell = [zeros(n_wt, 1); ones(n_hom, 1)];
R_cell = categorical([retina_id_wt(:); retina_id_hom(:)]);

pvals_glmm = nan(1, length(clusters));
OR_glmm = nan(1, length(clusters));
beta_glmm = nan(1, length(clusters));

for cc = clusters
    Y_cell = [double(group_idx_wt(:) == cc); double(group_idx_hom(:) == cc)];
    tbl_glmm = table(Y_cell, G_cell, R_cell, nTrials_cell, ...
        'VariableNames', {'Y', 'Genotype', 'RetinaID', 'nTrials'});
    try
        mdl_glmm = fitglme(tbl_glmm, 'Y ~ Genotype + (1|RetinaID)', ...
            'Distribution', 'Binomial', ...
            'BinomialSize', 'nTrials', ...
            'FitMethod', 'Laplace');
        ct = mdl_glmm.Coefficients;
        ix = strcmp(ct.Name, 'Genotype');
        if any(ix)
            beta_glmm(cc) = ct.Estimate(ix);
            OR_glmm(cc) = exp(ct.Estimate(ix));
            pvals_glmm(cc) = ct.pValue(ix);
        end
    catch ME
        warning('GLMM failed for cluster %d: %s', cc, ME.message);
    end
end

m_glmm = length(clusters);
pvals_glmm_bonf = pvals_glmm * m_glmm;
pvals_glmm_bonf(pvals_glmm_bonf > 1) = 1;

disp('--- Binomial GLMM (cell-level): Y~Genotype+(1|Retina), Bonferroni ---');
fprintf('N cells: WT=%d, HOM=%d; N retinas: WT=%d, HOM=%d\n', ...
    n_wt, n_hom, nRet_wt, nRet_hom);
for cc = clusters
    if isnan(pvals_glmm(cc))
        fprintf('Cluster %d: fit failed or incomplete\n', cc);
    else
        fprintf('Cluster %d: OR(HOM vs WT)=%.3f, p=%.3g, pBonf=%.3g\n', ...
            cc, OR_glmm(cc), pvals_glmm(cc), pvals_glmm_bonf(cc));
    end
end






%% Auxiliary functions:


function display_cluster_activity(group_idx,chirps)
% function to display activity of cells in chirp analysis ordered by
% clusters

    % 1. Sort cells by group index
    [sorted_groups, sort_idx] = sort(group_idx);
    chirps_sorted = chirps(sort_idx, :);
    
    % 2. Plot using imagesc
    figure('Position', [200,300, 600,900]);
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

% Helper ternary (MATLAB doesn't have one built-in)
function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
