% DSI distribution figure;

clear;
path_mut = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/dsi/grouped_data/all_dsi_IGLON5_hom.mat';
path_wt = '<DATA_ROOT>/thy1jrgeco8.5/dsi/grouped_data/all_dsi_Thy1JRGECO8_5.mat';


% Which retina each FOV belongs to: wt_id_retina(i) = retina ID for FOV i.
% E.g. FOV 1 and 2 → retina 1, FOV 3 → retina 2, FOV 4,5,6 → retina 2,3,4, ...
wt_id_retina = [1,1,2,2,2,3,4,4,4,5,5,5,6,6,7];
wt_id_mut = [1,2,3,3,3,4,4,4,5,5,5,6,6,6,7,7,8,9,9,10,10,11,11,11];

%%
threshold_dsi = 0.3; 
threshold_dsp = 0.05;

dsi_mut = load(path_mut).data;
dsi_wt = load(path_wt).data;


% get all value of DSIs
[val_dsi_mut, val_dsp_mut] = get_DSIs(dsi_mut); 
[val_dsi_wt, val_dsp_wt] = get_DSIs(dsi_wt); 

val_dsi_mut_plt = val_dsi_mut(find(val_dsp_mut < threshold_dsp),1);
val_dsi_wt_plt = val_dsi_wt(find(val_dsp_wt < threshold_dsp),1);


%% This is the official plot for the figure
[~,~,count_str] = plot_histogram_comparison(val_dsi_wt_plt, val_dsi_mut_plt, [], 'DSI', 0.05);

% plot as cumulative (CDF)
bin_centers_1 = count_str.edg1(1:end-1) + diff(count_str.edg1) / 2; % Calculate bin centers
cdf_1 = cumsum(count_str.val1) * diff(count_str.edg1(1:2)); % Cumulative sum and scale by bin width
bin_centers_2 = count_str.edg2(1:end-1) + diff(count_str.edg2) / 2; % Calculate bin centers
cdf_2 = cumsum(count_str.val2) * diff(count_str.edg2(1:2)); % Cumulative sum and scale by bin width
% bin_centers_3 = count_str.edg3(1:end-1) + diff(count_str.edg3) / 2; % Calculate bin centers
% cdf_3 = cumsum(count_str.val3) * diff(count_str.edg3(1:2)); % Cumulative sum and scale by bin width

% display cdf
figure;
plot(bin_centers_1, cdf_1, '-k', 'LineWidth', 2);
hold on
plot(bin_centers_2, cdf_2, '-r', 'LineWidth', 2);
% plot(bin_centers_3, cdf_3, '-b', 'LineWidth', 2);
ylabel('CDF');
xlabel('DSI Index');

ax=gca;
ax.FontSize = 15;
ax.Box = 'off';
ax.LineWidth = 2;


%% STAT mixed effect models



threshold_dsp = 0.05;

% ---- WT: cells per FOV ----
n_cells_wt_per_fov  = arrayfun(@(ii) numel(dsi_wt(ii).vecTheta), (1:numel(dsi_wt))');
start_wt = [1; 1 + cumsum(n_cells_wt_per_fov(1:end-1))];
stop_wt  = cumsum(n_cells_wt_per_fov);

dsi_wt_psig = [];
retina_wt_psig = [];

for iFOV = 1:numel(dsi_wt)
    idx = start_wt(iFOV):stop_wt(iFOV);                 % global indices into val_dsi_wt / val_dsp_wt
    sig = (val_dsp_wt(idx) < threshold_dsp);            % ONLY p-significance

    dsi_wt_psig     = [dsi_wt_psig;     val_dsi_wt(idx(sig))];
    retina_wt_psig  = [retina_wt_psig;  repmat(wt_id_retina(iFOV), sum(sig), 1)];
end

% ---- MUT: cells per FOV ----
n_cells_mut_per_fov = arrayfun(@(ii) numel(dsi_mut(ii).vecTheta), (1:numel(dsi_mut))');
start_mut = [1; 1 + cumsum(n_cells_mut_per_fov(1:end-1))];
stop_mut  = cumsum(n_cells_mut_per_fov);

dsi_mut_psig = [];
retina_mut_psig = [];

for iFOV = 1:numel(dsi_mut)
    idx = start_mut(iFOV):stop_mut(iFOV);
    sig = (val_dsp_mut(idx) < threshold_dsp);           % ONLY p-significance

    dsi_mut_psig    = [dsi_mut_psig;    val_dsi_mut(idx(sig))];
    retina_mut_psig = [retina_mut_psig; repmat(wt_id_mut(iFOV), sum(sig), 1)];
end

fprintf('WT p-sig cells:  %d\n', numel(dsi_wt_psig));
fprintf('MUT p-sig cells: %d\n', numel(dsi_mut_psig));

DSI = [dsi_wt_psig; dsi_mut_psig];

Genotype = [repmat("WT",  numel(dsi_wt_psig),  1);
            repmat("MUT", numel(dsi_mut_psig), 1)];

RetinaID = [ "WT_"  + string(retina_wt_psig(:));
             "MUT_" + string(retina_mut_psig(:)) ];

tbl = table(DSI, categorical(Genotype), categorical(RetinaID), ...
    'VariableNames', {'DSI','Genotype','RetinaID'});

mdl = fitlme(tbl, 'DSI ~ Genotype + (1|RetinaID)', 'FitMethod','ML');
disp(mdl)
disp(anova(mdl))


%% box plot of average DSI per retina

% Compute mean DSI per retina for WT and MUT, using only p‑significant cells
mean_dsi_wt  = accumarray(retina_wt_psig,  dsi_wt_psig,  [], @mean);   % one value per WT retina
mean_dsi_mut = accumarray(retina_mut_psig, dsi_mut_psig, [], @mean);   % one value per MUT retina

% Concatenate and build grouping variable
mean_dsi_all = [mean_dsi_wt; mean_dsi_mut];
group_all    = [repmat({'WT'},  numel(mean_dsi_wt),  1); ...
                repmat({'MUT'}, numel(mean_dsi_mut), 1)];

% Box plot
figure;
boxplot(mean_dsi_all, group_all);
ylabel('Mean DSI per retina');
xlabel('Genotype');

ax = gca;
ax.FontSize  = 15;
ax.Box       = 'off';
ax.LineWidth = 2;

hold on;
g = grp2idx(group_all);
scatter(g + (rand(size(g))-0.5)*0.05, mean_dsi_all, ...
        60, 'k', 'filled', 'MarkerFaceAlpha', 0.8, 'MarkerEdgeColor', 'k');

%%
% Two-sided Mann–Whitney (Wilcoxon rank-sum): independent samples of retinas
[p_rs, h_rs, stats_rs] = ranksum(mean_dsi_wt, mean_dsi_mut);

fprintf('Mann-Whitney U (mean DSI per retina): p = %.4g\n', p_rs);
if isfield(stats_rs, 'ranksum')
    fprintf('U statistic = %.4g\n', stats_rs.ranksum);
end

%%
function [out_DSIs, out_DSp] = get_DSIs(in_data) 
    out_DSIs = [];
    out_DSp = [];
    for jj = 1 : size(in_data, 1)
        out_DSIs = [out_DSIs; in_data(jj).DSIs];
        out_DSp = [out_DSp; in_data(jj).DSp];
    end
end