% test_example_rf.m — compare spatial RFs before vs after drug (matched ROIs, DS cells)
%
% Prerequisite: get_data_gabazine.m (gabazine_fov_*.mat) and ROIMatchPub match file.

clear;

%% Paths
data_root = '<DATA_ROOT>/gabazine experiment/after_projector_change/wt/retina2';

% Recording used for the figure: gabazine_fov_20260922-164530.mat (the file names below carry this date)
path_before_gabazine = fullfile(data_root, 'grouped_fov', 'gabazine_fov_<BEFORE_ID>.mat');
% Recording used for the figure: gabazine_fov_20260922-171233.mat (the file names below carry this date)
path_after_gabazine  = fullfile(data_root, 'grouped_fov', 'gabazine_fov_<AFTER_ID>.mat');
% Recording used for the figure: roi_match_20260922_164530_171233.mat (the file names below carry this date)
path_roi_match = fullfile(data_root, 'roi_match_<BEFORE_ID>_<AFTER_ID>.mat');

label_before = 'Before gabazine';
label_after  = 'After gabazine';

%% Params
DSI_thr = 0.3;
DSp_thr = 0.05;
SNR_thr_dB = 15;          % drop pair if RF SNR is below this in before OR after

clim_spatial = [-0.2 0.2];
clim_st = [-0.1 0.1];     % PD-aligned space-time RF (get_temporalspatial_RF_together)
st_t_min_s = -0.7;        % crop of lag axis (s)
st_t_max_s = 0.7;
pixelSize_mm = 10 / 1000; % checkers: 10 um / pixel (same as other RF scripts)
cent_size_max_px = 2000;  % drop unrealistically large centre masks
tiles_per_fig = 20;
n_cols_pair = 4;

this_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(this_dir);
addpath(fullfile(repo_root, 'direction_selectivity'));
addpath(fullfile(repo_root, 'receptive_fields'));
addpath(fullfile(repo_root, 'downloaded_from_Matlab_Central'));
addpath('<REPO_ROOT>/analysis_retina_from_Div/RFAnalysis');
addpath('<REPO_ROOT>/analysis_retina_from_Div/from_mathworks_file_exchange/othercolor');

%% Load
S_b = load(path_before_gabazine);
S_a = load(path_after_gabazine);
roi_map = load(path_roi_match);

fov_b = unwrap_fov(S_b);
fov_a = unwrap_fov(S_a);
cells_b = fov_b.cells(:);
cells_a = fov_a.cells(:);

fprintf('Loaded %s: %d cells\n', label_before, numel(cells_b));
fprintf('Loaded %s:  %d cells\n', label_after, numel(cells_a));

%% Keep only matched ROI
% ROIMatchPub IDs are ranks among Suite2p iscell==1 cells, not full ROI index.
% DataGathering keeps all ROIs, so remap rank -> find(iscell==1).
map_mat = get_roi_map(roi_map);
rank_b = map_mat(:, 1);
rank_a = map_mat(:, 2);
is_b = load_iscell_ids(fov_b);
is_a = load_iscell_ids(fov_a);
idx_b = remap_roimatch_ids(rank_b, is_b, numel(cells_b), label_before);
idx_a = remap_roimatch_ids(rank_a, is_a, numel(cells_a), label_after);
valid_map = idx_b > 0 & idx_a > 0 & isfinite(idx_b) & isfinite(idx_a) ...
    & idx_b <= numel(cells_b) & idx_a <= numel(cells_a);
idx_b = idx_b(valid_map);
idx_a = idx_a(valid_map);
n_matched = numel(idx_b);
fprintf('Matched ROI pairs: %d\n', n_matched);

if n_matched == 0
    error('No valid matched ROI pairs. Check roi_match file and FOV cell counts.');
end


%% Plot centroids of matched ROI to see if they are selected correctly
xy_b_m = [[cells_b(idx_b).x_pos]', [cells_b(idx_b).y_pos]'];
xy_a_m = [[cells_a(idx_a).x_pos]', [cells_a(idx_a).y_pos]'];
dxy = xy_b_m - xy_a_m;
pair_dist = hypot(dxy(:,1), dxy(:,2));
fprintf('Pair centroid distance: median=%.1f px  p95=%.1f px  max=%.1f px\n', ...
    median(pair_dist, 'omitnan'), prctile(pair_dist, 95), max(pair_dist, [], 'omitnan'));

figure('Name', 'Matched ROI centroids', 'Color', 'w');
axis image; hold on;
plot([xy_b_m(:,1) xy_a_m(:,1)]', [xy_b_m(:,2) xy_a_m(:,2)]', ...
    'Color', [0.75 0.75 0.75], 'LineWidth', 0.4, 'HandleVisibility', 'off');
h_b = plot(xy_b_m(:,1), xy_b_m(:,2), 'o', 'Color', [0.85 0.15 0.15], ...
    'MarkerSize', 6, 'LineWidth', 1.3);
h_a = plot(xy_a_m(:,1), xy_a_m(:,2), 'o', 'Color', [0.15 0.45 0.85], ...
    'MarkerSize', 6, 'LineWidth', 1.3);
legend([h_b h_a], {label_before, label_after}, 'Location', 'best');
title(sprintf('Matched ROIs (n=%d)', n_matched));
xlabel('x (px)'); ylabel('y (px)');

figure('Name', 'Matched pair shift QC', 'Color', 'w');
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
histogram(pair_dist);
xlabel('Centroid distance (px)');
ylabel('Count');
title('Matched pair shift');
nexttile;
scatter(dxy(:,1), dxy(:,2), 12, 'filled');
axis equal; grid on;
xlabel('\Delta x (px)'); ylabel('\Delta y (px)');
title('Pair shift (tight blob = match + drift)');


%% Get DS cells of matched ROI 
ds_before_pairs = arrayfun(@(k) cell_is_ds(cells_b(idx_b(k)), DSI_thr, DSp_thr), 1:n_matched);
ds_after_pairs  = arrayfun(@(k) cell_is_ds(cells_a(idx_a(k)), DSI_thr, DSp_thr), 1:n_matched);
ds_mask = ds_before_pairs;  % DS defined on before-drug session
n_ds = sum(ds_mask);
fprintf('DS matched pairs (before, DSI>%.2g, DSp<%.2g): %d\n', DSI_thr, DSp_thr, n_ds);
fprintf('  DS before: %d | DS after: %d | both: %d\n', ...
    sum(ds_before_pairs), sum(ds_after_pairs), sum(ds_before_pairs & ds_after_pairs));

idx_b_ds = idx_b(ds_mask);
idx_a_ds = idx_a(ds_mask);

if n_ds == 0
    warning('No matched DS cells — check DSI in grouped FOV files.');
    return;
end


%% Manual clean: keep / drop matched DS pairs
% uncomment in case of performing manual cleaning
resp_bars_b = stack_bar_activity(cells_b, idx_b_ds);
resp_bars_a = stack_bar_activity(cells_a, idx_a_ds);
% 
% n_dir = 8;
% if isfield(fov_b, 'bar_angles') && ~isempty(fov_b.bar_angles)
%     n_dir = numel(fov_b.bar_angles);
% end
% n_t = size(resp_bars_b, 2) / n_dir;
% assert(n_t == round(n_t), 'bar_cell_activity length is not n_dir * n_t');
% 
% keep = true(n_ds, 1);
% k = 1;
% fig_clean = figure(100);
% set(fig_clean, 'Color', 'w', 'Name', 'Keep/drop DS pair', ...
%     'KeyPressFcn', '', 'WindowStyle', 'normal');
% 
% while k >= 1 && k <= n_ds
%     yb = resp_bars_b(k, :);
%     ya = resp_bars_a(k, :);
%     ylims = [min([yb ya], [], 'omitnan'), max([yb ya], [], 'omitnan')];
%     if ylims(1) == ylims(2), ylims = ylims + [-0.05 0.05]; end
% 
%     rb = cells_b(idx_b_ds(k)).bar_response; rb = rb(:)';
%     ra = cells_a(idx_a_ds(k)).bar_response; ra = ra(:)';
%     thb = cells_b(idx_b_ds(k)).vecTheta;
%     tha = cells_a(idx_a_ds(k)).vecTheta;
%     ang = (0:n_dir-1) * (2*pi/n_dir);
% 
%     clf(fig_clean);
%     tl = tiledlayout(fig_clean, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
% 
%     nexttile; hold on;
%     plot_bar_trace_by_dir(yb, n_dir, n_t, thb);
%     ylim(ylims); ylabel('bar activity');
%     title(sprintf('BEFORE ROI %d  (%d/%d)  DSI=%.2f  p=%.3g', ...
%         idx_b_ds(k), k, n_ds, cells_b(idx_b_ds(k)).DSI, cells_b(idx_b_ds(k)).DSp));
% 
%     nexttile;
%     polarplot_tuning(ang, rb, thb);
%     title('Before tuning');
% 
%     nexttile; hold on;
%     plot_bar_trace_by_dir(ya, n_dir, n_t, tha);
%     ylim(ylims); ylabel('bar activity');
%     title(sprintf('AFTER ROI %d  DSI=%.2f  p=%.3g', ...
%         idx_a_ds(k), cells_a(idx_a_ds(k)).DSI, cells_a(idx_a_ds(k)).DSp));
% 
%     nexttile;
%     polarplot_tuning(ang, ra, tha);
%     title('After tuning');
% 
%     title(tl, sprintf('enter/space = keep   n = drop   b = back   q = quit (keep rest)   dropped %d', ...
%         sum(~keep)));
%     drawnow;
% 
%     waitforbuttonpress;
%     ch = get(fig_clean, 'CurrentCharacter');
%     switch lower(ch)
%         case {char(13), char(32), 'y'}   % enter / space / y
%             keep(k) = true;
%             k = k + 1;
%         case 'n'
%             keep(k) = false;
%             k = k + 1;
%         case 'b'
%             k = max(1, k - 1);
%         case 'q'
%             break
%     end
% end
% close(fig_clean);
% 
% idx_b_ds = idx_b_ds(keep);
% idx_a_ds = idx_a_ds(keep);
% resp_bars_b = resp_bars_b(keep, :);
% resp_bars_a = resp_bars_a(keep, :);
% n_ds = sum(keep);
% fprintf('Kept %d / %d DS pairs after manual cleaning\n', n_ds, numel(keep));


%% Plot DSI / bar activity: same cells before vs after
% Use traces already stacked + filtered above. Do not recat from the struct
% (empty bar_cell_activity is skipped by cat and rows no longer match idx).
if size(resp_bars_b, 1) ~= n_ds || size(resp_bars_a, 1) ~= n_ds
    resp_bars_b = stack_bar_activity(cells_b, idx_b_ds);
    resp_bars_a = stack_bar_activity(cells_a, idx_a_ds);
end

n_k = 4;
pd_b = arrayfun(@(k) cell_pd(cells_b(idx_b_ds(k))), 1:n_ds)';
if any(~isfinite(pd_b))
    error('%d cells missing PDs/vecTheta — cannot cluster on PD.', sum(~isfinite(pd_b)));
end
[x_pd, y_pd] = pol2cart(pd_b, ones(size(pd_b)));
cluster_b = kmeans([x_pd, y_pd], n_k, 'Replicates', 10);
[cluster_sorted, order] = sort(cluster_b);
cols = lines(n_k);

n_dir = 8;
if isfield(fov_b, 'bar_angles') && ~isempty(fov_b.bar_angles)
    n_dir = numel(fov_b.bar_angles);
end

clim_act = max(abs([resp_bars_b(:); resp_bars_a(:)]), [], 'omitnan') * [-1 1];
if ~all(isfinite(clim_act)) || clim_act(1) == clim_act(2)
    clim_act = [-1 1];
end

figure('Name', 'Bar activity — k-means on BEFORE PDs', 'Color', 'w');
tlh = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot_clustered_heatmap(resp_bars_b(order, :), cluster_sorted, clim_act, n_dir, cols);
title(label_before);
nexttile;
plot_clustered_heatmap(resp_bars_a(order, :), cluster_sorted, clim_act, n_dir, cols);
title(label_after);
title(tlh, sprintf('Same row order (k-means on before PDs, k=%d) | n=%d', n_k, n_ds));

th_b = arrayfun(@(k) cells_b(idx_b_ds(k)).vecTheta, 1:n_ds)';
th_a = arrayfun(@(k) cells_a(idx_a_ds(k)).vecTheta, 1:n_ds)';
dsi_b = arrayfun(@(k) cells_b(idx_b_ds(k)).DSI, 1:n_ds)';
dsi_a = arrayfun(@(k) cells_a(idx_a_ds(k)).DSI, 1:n_ds)';

figure('Name', 'PD vectors — before vs after', 'Color', 'w');
tlp = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot_pd_arrows(th_b, dsi_b, cluster_b, cols);
title(label_before);
nexttile;
plot_pd_arrows(th_a, dsi_a, cluster_b, cols);   % colour = BEFORE cluster
title(label_after);
title(tlp, 'PD vector (length = DSI, rlim 0–1), coloured by before PD k-means');
ok = isfinite(dsi_b) & isfinite(dsi_a);
db = dsi_b(ok); da = dsi_a(ok);
mu_b = mean(db); mu_a = mean(da);
p_dsi = NaN;
if numel(db) >= 2 && exist('signrank', 'file') == 2
    p_dsi = signrank(db, da);
end
fprintf('DSI (n=%d): before %.3f  after %.3f  Wilcoxon p=%.3g\n', ...
    numel(db), mu_b, mu_a, p_dsi);

figure('Name', 'DSI — before vs after', 'Color', 'w');
tld = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile; hold on;
plot([1 2], [db da], 'o-', 'Color', [0.65 0.65 0.65], ...
    'MarkerFaceColor', [0.3 0.3 0.3], 'MarkerSize', 5, 'LineWidth', 0.8);
plot([1 2], [mu_b mu_a], 'kd--', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'LineWidth', 2);
xlim([0.5 2.5]); ylim([-0.2 1]);
xticks([1 2]); xticklabels({label_before, label_after});
ylabel('DSI');
title(sprintf('Paired cells (n=%d)', numel(db)));
box off;

nexttile; hold on;
scatter(db, da, 36, 'filled', 'MarkerFaceColor', [0.2 0.2 0.2], 'MarkerEdgeColor', 'none');
plot([-0.2 1], [-0.2 1], 'k--', 'LineWidth', 1);
xlim([-0.2 1]); ylim([-0.2 1]); axis square;
xlabel(sprintf('%s DSI', label_before));
ylabel(sprintf('%s DSI', label_after));
if isfinite(p_dsi)
    title(sprintf('Identity | p = %.3g', p_dsi));
else
    title('Identity');
end
title(tld, 'DSI same matched DS cells');





%% Get good SNR RF and plot before and after gabazine
spatial_ds_b = stack_spatial(cells_b, idx_b_ds);
spatial_ds_a = stack_spatial(cells_a, idx_a_ds);

% %% Plot RF before and after gabazine no SNR filtering.

% plot_rf_pair_zoo(spatial_ds_b, spatial_ds_a, cells_b, cells_a, idx_b_ds, idx_a_ds, ...
%     clim_spatial, tiles_per_fig, n_cols_pair, ...
%     sprintf('Matched DS cells | %s vs %s', label_before, label_after), false);

snr_b = arrayfun(@(k) cell_snr(cells_b(idx_b_ds(k)), spatial_ds_b(:, :, k)), 1:n_ds)';
snr_a = arrayfun(@(k) cell_snr(cells_a(idx_a_ds(k)), spatial_ds_a(:, :, k)), 1:n_ds)';
good_snr = snr_b > SNR_thr_dB & snr_a > SNR_thr_dB;
n_drop = n_ds - sum(good_snr);
fprintf('SNR filter (>%.0f dB both): keep %d / %d DS pairs (dropped %d)\n', ...
    SNR_thr_dB, sum(good_snr), n_ds, n_drop);

idx_b_good = idx_b_ds(good_snr);
idx_a_good = idx_a_ds(good_snr);
spatial_b = spatial_ds_b(:, :, good_snr);
spatial_a = spatial_ds_a(:, :, good_snr);
n_good = numel(idx_b_good);

if n_good == 0
    warning('No DS pairs pass SNR in both sessions.');
    return;
end

pixelArea_mm2 = pixelSize_mm^2;
[cent_b, mask_b] = stack_center(cells_b, idx_b_good, spatial_b, pixelArea_mm2);
[cent_a, mask_a] = stack_center(cells_a, idx_a_good, spatial_a, pixelArea_mm2);

plot_rf_pair_zoo(spatial_b, spatial_a, cells_b, cells_a, idx_b_good, idx_a_good, ...
    clim_spatial, tiles_per_fig, n_cols_pair, ...
    sprintf('Good SNR DS (>%g dB both) | %s vs %s', SNR_thr_dB, label_before, label_after), ...
    true, mask_b, mask_a, cent_b, cent_a);

%% Plot average RF spatial
avg_b = mean(spatial_b, 3, 'omitnan');
avg_a = mean(spatial_a, 3, 'omitnan');

figure('Name', 'Mean spatial RF — matched DS, high SNR');
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; plot_spatial_rf(avg_b, clim_spatial, sprintf('%s (n=%d)', label_before, n_good));
nexttile; plot_spatial_rf(avg_a, clim_spatial, sprintf('%s (n=%d)', label_after, n_good));
%nexttile; plot_spatial_rf(avg_a - avg_b, [-0.15 0.15], 'After − Before');
sgtitle(sprintf('Population mean spatial RF | DS-before, SNR>%.0f dB both', SNR_thr_dB), ...
    'FontWeight', 'bold');

%% Plot center quantification
valid_cent = isfinite(cent_b) & isfinite(cent_a) & cent_b > 0 & cent_a > 0 ...
    & (cent_b / pixelArea_mm2) < cent_size_max_px ...
    & (cent_a / pixelArea_mm2) < cent_size_max_px;
n_cent = sum(valid_cent);
fprintf('Centre size: %d / %d pairs with valid masks\n', n_cent, n_good);

if n_cent == 0
    warning('No valid centre sizes — skipping quantification figure.');
else
    cb = cent_b(valid_cent);
    ca = cent_a(valid_cent);
    mu_b = mean(cb);
    mu_a = mean(ca);
    sem_b = std(cb) / sqrt(n_cent);
    sem_a = std(ca) / sqrt(n_cent);
    p_sr = NaN;
    if n_cent >= 2 && exist('signrank', 'file') == 2
        p_sr = signrank(cb, ca);
    end

    fprintf('Centre size (mm^2, n=%d):\n', n_cent);
    fprintf('  %s: %.4f ± %.4f (mean ± SEM)\n', label_before, mu_b, sem_b);
    fprintf('  %s:  %.4f ± %.4f\n', label_after, mu_a, sem_a);
    fprintf('  After/before ratio: %.2f\n', mu_a / max(mu_b, eps));
    if isfinite(p_sr)
        fprintf('  Wilcoxon signed-rank p = %.3g\n', p_sr);
    end

    figure('Name', 'RF centre size — before vs after');
    tlq = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    nexttile; hold on;
    plot([1 2], [cb ca], 'o-', 'Color', [0.65 0.65 0.65], ...
        'MarkerFaceColor', [0.3 0.3 0.3], 'MarkerSize', 5, 'LineWidth', 0.8);
    plot([1 2], [mu_b mu_a],'ko--', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'LineWidth', 2, 'Color', 'k');
    xlim([0.5 2.5]);
    ylabel('Centre size (mm^2)');
    xticks([1 2]);
    xticklabels({label_before, label_after});
    title(sprintf('Paired cells (n=%d)', n_cent));
    box off;

    nexttile; hold on;
    scatter(cb, ca, 36, 'filled', 'MarkerFaceColor', [0.2 0.2 0.2], ...
        'MarkerEdgeColor', 'none');
    lims = [0, max([cb; ca; eps]) * 1.1];
    plot(lims, lims, 'k--', 'LineWidth', 1);
    xlim(lims); ylim(lims);
    axis square;
    xlabel(sprintf('%s (mm^2)', label_before));
    ylabel(sprintf('%s (mm^2)', label_after));
    if isfinite(p_sr)
        title(sprintf('Identity | p = %.3g', p_sr));
    else
        title('Identity');
    end
    box off;

    title(tlq, sprintf('RF centre size | DS-before, SNR>%.0f dB both | nnz(mask) x (%.0f um)^2', ...
        SNR_thr_dB, pixelSize_mm * 1000), 'FontWeight', 'bold');
end

%% Plot temporal RF before and after gabazine
[temp_b, ok_tb] = stack_temporal(cells_b, idx_b_good);
[temp_a, ok_ta] = stack_temporal(cells_a, idx_a_good);
ok_t = ok_tb & ok_ta;
n_temp = sum(ok_t);
fprintf('Temporal RF: %d / %d good-SNR DS pairs with traces in both sessions\n', n_temp, n_good);

if n_temp == 0
    warning('No paired temporal RFs — skip temporal plots.');
else
    Tb = temp_b(ok_t, :);
    Ta = temp_a(ok_t, :);
    nT = size(Tb, 2);
    lat_s = load_rf_latencies(fov_b, nT);
    if isempty(lat_s)
        lat_s = load_rf_latencies(fov_a, nT);
    end
    if isempty(lat_s)
        warning('No filter_opt.latencies — temporal plots stay in bins.');
        lat_s = (1:nT)';
        lat_label = 'RF time bin';
        peak_ylab = 'Peak time bin';
        use_lat = false;
    else
        lat_label = 'Time (s)';
        peak_ylab = 'Peak latency (s)';
        use_lat = true;
    end

    peak_b = temporal_peak_bin(Tb);
    peak_a = temporal_peak_bin(Ta);
    [~, ord_t] = sort(peak_b, 'ascend', 'MissingPlacement', 'last');
    Tb = Tb(ord_t, :);
    Ta = Ta(ord_t, :);
    peak_b = peak_b(ord_t);
    peak_a = peak_a(ord_t);
    if use_lat
        peak_b = latency_at_bin(lat_s, peak_b);
        peak_a = latency_at_bin(lat_s, peak_a);
    end

    clim_t = temporal_clim(Tb, Ta);
    col_b = [0 0 0];
    col_a = [144 0 0] / 255;

    figure('Name', 'Temporal RF heatmap — before vs after', 'Color', 'w');
    tlth = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile;
    plot_temporal_heatmap(Tb, sprintf('%s (n=%d)', label_before, n_temp), clim_t, lat_s, lat_label);
    nexttile;
    plot_temporal_heatmap(Ta, sprintf('%s (n=%d)', label_after, n_temp), clim_t, lat_s, lat_label);
    title(tlth, sprintf('Matched DS temporal RF | SNR>%.0f dB both | rows sorted by before peak', ...
        SNR_thr_dB), 'FontWeight', 'bold');

    figure('Name', 'Temporal RF mean — before vs after', 'Color', 'w');
    hold on;
    plot_mean_sem_trace(Tb, col_b, label_before, lat_s);
    plot_mean_sem_trace(Ta, col_a, label_after, lat_s);
    xlabel(lat_label);
    ylabel('AU');
    title(sprintf('Population mean \\pm SEM | n=%d pairs', n_temp));
    legend('Location', 'best');
    if use_lat && min(lat_s) < 0 && max(lat_s) > 0
        xline(0, 'k:', 'HandleVisibility', 'off');
    end
    box off;

    ok_pk = isfinite(peak_b) & isfinite(peak_a);
    pb = peak_b(ok_pk);
    pa = peak_a(ok_pk);
    p_peak = NaN;
    if numel(pb) >= 2 && exist('signrank', 'file') == 2
        p_peak = signrank(pb, pa);
    end
    if use_lat
        fprintf('Temporal peak latency (n=%d): before %.3f s  after %.3f s  Wilcoxon p=%.3g\n', ...
            numel(pb), mean(pb), mean(pa), p_peak);
    else
        fprintf('Temporal peak bin (n=%d): before %.1f  after %.1f  Wilcoxon p=%.3g\n', ...
            numel(pb), mean(pb), mean(pa), p_peak);
    end

    figure('Name', 'Temporal RF peak latency — before vs after', 'Color', 'w');
    tlpk = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile; hold on;
    plot([1 2], [pb pa], 'o-', 'Color', [0.65 0.65 0.65], ...
        'MarkerFaceColor', [0.3 0.3 0.3], 'MarkerSize', 5, 'LineWidth', 0.8);
    plot([1 2], [mean(pb) mean(pa)], 'kd--', 'MarkerFaceColor', 'k', ...
        'MarkerSize', 8, 'LineWidth', 2);
    xlim([0.5 2.5]);
    xticks([1 2]); xticklabels({label_before, label_after});
    ylabel(peak_ylab);
    title(sprintf('Paired cells (n=%d)', numel(pb)));
    box off;

    nexttile; hold on;
    scatter(pb, pa, 36, 'filled', 'MarkerFaceColor', [0.2 0.2 0.2], 'MarkerEdgeColor', 'none');
    lims = [min([pb; pa]), max([pb; pa])];
    if lims(1) == lims(2), lims = lims + [-0.05 0.05]; end
    pad = 0.05 * max(diff(lims), eps);
    lims = [lims(1) - pad, lims(2) + pad];
    plot(lims, lims, 'k--', 'LineWidth', 1);
    xlim(lims); ylim(lims); axis square;
    xlabel(sprintf('%s %s', label_before, lower(peak_ylab)));
    ylabel(sprintf('%s %s', label_after, lower(peak_ylab)));
    if isfinite(p_peak)
        title(sprintf('Identity | p = %.3g', p_peak));
    else
        title('Identity');
    end
    title(tlpk, 'Temporal RF peak latency (max |amp|)');
end

%% Population space-time RF (as get_temporalspatial_RF_together.m)
[F_b, lat_st, ok_fb] = load_norm_filter_4d(fov_b);
[F_a, lat_st_a, ok_fa] = load_norm_filter_4d(fov_a);
if ~ok_fb || ~ok_fa
    warning('Could not load normalized rf.filter — skip space-time RF plot.');
else
    if isempty(lat_st) && ~isempty(lat_st_a)
        lat_st = lat_st_a;
    end
    theta_pd = arrayfun(@(k) cell_theta(cells_b(idx_b_good(k))), 1:n_good)';
    [ST_b, ok_st_b] = build_pd_aligned_spatiotemp(F_b, idx_b_good, cells_b, theta_pd);
    [ST_a, ok_st_a] = build_pd_aligned_spatiotemp(F_a, idx_a_good, cells_a, theta_pd);
    ok_st = ok_st_b & ok_st_a;
    n_st = sum(ok_st);
    if n_st == 0
        warning('No cells with PD-aligned space-time RF — skip plot.');
    else
        ST_b = ST_b(:, :, ok_st);
        ST_a = ST_a(:, :, ok_st);
        nT_st = min(size(ST_b, 1), size(ST_a, 1));
        nX_st = min(size(ST_b, 2), size(ST_a, 2));
        ST_b = ST_b(1:nT_st, 1:nX_st, :);
        ST_a = ST_a(1:nT_st, 1:nX_st, :);
        if isempty(lat_st) || numel(lat_st) < nT_st
            lat_st = (1:nT_st)';
            lat_plot = lat_st;
            ylab_st = 'RF time bin';
        else
            lat_st = lat_st(1:nT_st);
            keep_t = lat_st >= st_t_min_s & lat_st <= st_t_max_s;
            if ~any(keep_t)
                keep_t = true(nT_st, 1);
            end
            ST_b = ST_b(keep_t, :, :);
            ST_a = ST_a(keep_t, :, :);
            lat_plot = lat_st(keep_t) * 1000;
            ylab_st = 'Lag \Deltat (ms)';
        end
        x_um = ((1:nX_st) - (nX_st + 1) / 2) * pixelSize_mm * 1000;
        avg_b = mean(ST_b, 3, 'omitnan');
        avg_a = mean(ST_a, 3, 'omitnan');
        t_peak_b = spatiotemp_peak_bins(ST_b);
        t_ref = round(median(t_peak_b(isfinite(t_peak_b))));
        avg_b_al = mean(align_spatiotemp_to_ref(ST_b, t_peak_b, t_ref), 3, 'omitnan');
        avg_a_al = mean(align_spatiotemp_to_ref(ST_a, t_peak_b, t_ref), 3, 'omitnan');
        fprintf('Space-time RF: n=%d | t_ref bin=%d | PD from before\n', n_st, t_ref);

        figure('Name', 'Population spatiotemporal RF — before vs after', 'Color', 'w');
        tl_st = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        nexttile; plot_spatiotemp_rf(avg_b, x_um, lat_plot, clim_st, ylab_st, label_before);
        nexttile; plot_spatiotemp_rf(avg_a, x_um, lat_plot, clim_st, ylab_st, label_after);
        nexttile; plot_spatiotemp_rf(avg_b_al, x_um, lat_plot, clim_st, ylab_st, ...
            sprintf('%s (aligned to before peak)', label_before));
        nexttile; plot_spatiotemp_rf(avg_a_al, x_um, lat_plot, clim_st, ylab_st, ...
            sprintf('%s (aligned to before peak)', label_after));
        title(tl_st, sprintf(['PD-aligned space-time RF | DS-before, SNR>%.0f dB both | n=%d', ...
            '\nTop: no temporal shift  |  Bottom: each cell shifted to before peak'], ...
            SNR_thr_dB, n_st), 'FontWeight', 'bold');
    end
end

fprintf('\nDone. Matched=%d | DS-before=%d | good SNR=%d | centre size n=%d | temporal n=%d\n', ...
    n_matched, n_ds, n_good, n_cent, n_temp);


%% ===================== local functions =====================

function plot_bar_trace_by_dir(y, n_dir, n_t, theta)
    y = y(:)';
    plot(y, 'k', 'LineWidth', 1.2);
    xlim([1 numel(y)]);
    yl = [min(y, [], 'omitnan'), max(y, [], 'omitnan')];
    if ~all(isfinite(yl)) || yl(1) == yl(2)
        yl = [0 1];
    end
    n_t = round(n_t);
    hold on;
    if ~isempty(theta) && isfinite(theta) && n_dir > 0
        pd = round(theta / (2 * pi / n_dir)) + 1;
        pd = mod(pd - 1, n_dir) + 1;
        xl = [(pd - 1) * n_t + 1, pd * n_t];
        patch([xl(1) xl(2) xl(2) xl(1)], [yl(1) yl(1) yl(2) yl(2)], ...
            [1 0.9 0.7], 'EdgeColor', 'none', 'FaceAlpha', 0.25);
    end
    for d = 1:n_dir
        x0 = (d - 1) * n_t + 1;
        xline(x0, 'Color', [0.75 0.75 0.75]);
        text(x0 + n_t / 2, yl(2), sprintf('%d', round((d - 1) * 360 / n_dir)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
            'FontSize', 8, 'Color', [0.4 0.4 0.4]);
    end
    uistack(findobj(gca, 'Type', 'line', '-and', 'Color', [0 0 0]), 'top');
end

function polarplot_tuning(ang, r, theta)
    if isempty(r) || numel(r) ~= numel(ang)
        axis off;
        return;
    end
    r = r(:)';
    ang = ang(:)';
    polarplot([ang ang(1)], [r r(1)], 'k-', 'LineWidth', 1.4);
    hold on;
    if ~isempty(theta) && isfinite(theta)
        rmax = max(r, [], 'omitnan');
        if ~(rmax > 0), rmax = 1; end
        polarplot([theta theta], [0 rmax], 'r', 'LineWidth', 1.5);
    end
end

function M = stack_bar_activity(cells, idx)
    idx = idx(:);
    n = numel(idx);
    rows = cell(n, 1);
    for k = 1:n
        y = cells(idx(k)).bar_cell_activity;
        if isempty(y)
            error('Empty bar_cell_activity for ROI %d (pair %d/%d). Re-run get_data_gabazine.m.', ...
                idx(k), k, n);
        end
        rows{k} = y(:)';
    end
    lens = cellfun(@numel, rows);
    if numel(unique(lens)) ~= 1
        error('bar_cell_activity lengths differ across cells: %s', mat2str(unique(lens)'));
    end
    M = vertcat(rows{:});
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
        fprintf('%s: FOV already iscell-only (%d) — no remap\n', label, n_cells);
        idx = rank;
        return;
    end
    fprintf('%s: remapping ROIMatch ranks (1..%d iscell) -> %d full ROIs\n', ...
        label, n_iscell, n_cells);
    idx = nan(size(rank));
    ok = rank >= 1 & rank <= n_iscell & isfinite(rank);
    if ~all(ok)
        fprintf('  dropped %d ranks outside 1..%d\n', sum(~ok), n_iscell);
    end
    idx(ok) = iscell_ids(rank(ok));
end

function tf = cell_is_ds(c, dsi_thr, dsp_thr)
    tf = false;
    if isfield(c, 'is_ds') && ~isempty(c.is_ds)
        tf = logical(c.is_ds);
        return;
    end
    if isfield(c, 'DSI') && isfield(c, 'DSp') && ~isempty(c.DSI) && ~isempty(c.DSp)
        tf = c.DSp < dsp_thr & c.DSI > dsi_thr & isfinite(c.DSI) & isfinite(c.DSp);
    end
end

function snr = cell_snr(c, srf)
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
        return;
    end
    if nargin >= 2 && ~isempty(srf)
        s = srf(:);
        s = s(isfinite(s));
        if numel(s) >= 10
            peak = max(abs(s));
            noise = median(abs(s - median(s))) / 0.6745;
            if noise > 0
                snr = 20 * log10(peak / noise);
            end
        end
    end
end

function srf = cell_spatial(c)
    srf = [];
    if isfield(c, 'split_rf') && ~isempty(c.split_rf) && isfield(c.split_rf, 'spatial') ...
            && ~isempty(c.split_rf.spatial)
        srf = c.split_rf.spatial;
        return;
    end
    if isfield(c, 'gaussian_props') && ~isempty(c.gaussian_props) ...
            && isfield(c.gaussian_props, 'RFaroundpeak') ...
            && ~isempty(c.gaussian_props.RFaroundpeak)
        srf = c.gaussian_props.RFaroundpeak;
    end
end

function tr = cell_temporal(c)
    tr = [];
    if isfield(c, 'split_rf') && ~isempty(c.split_rf) ...
            && isfield(c.split_rf, 'temporal') && ~isempty(c.split_rf.temporal)
        tr = c.split_rf.temporal(:);
    end
end

function [M, valid] = stack_temporal(cells, idx)
    n = numel(idx);
    traces = cell(n, 1);
    for k = 1:n
        traces{k} = cell_temporal(cells(idx(k)));
    end
    lens = cellfun(@numel, traces);
    maxT = max([lens; 0]);
    M = nan(n, max(maxT, 1));
    valid = false(n, 1);
    if maxT == 0
        return;
    end
    M = nan(n, maxT);
    for k = 1:n
        tr = traces{k};
        if isempty(tr) || ~any(isfinite(tr))
            continue;
        end
        M(k, 1:numel(tr)) = tr(:)';
        valid(k) = true;
    end
end

function pk = temporal_peak_bin(M)
    n = size(M, 1);
    pk = nan(n, 1);
    for k = 1:n
        tr = M(k, :);
        if ~any(isfinite(tr)), continue; end
        [~, pk(k)] = max(abs(tr), [], 'omitnan');
    end
end

function clim = temporal_clim(M1, M2)
    v = abs([M1(:); M2(:)]);
    v = v(isfinite(v));
    if isempty(v) || max(v) == 0
        clim = [-0.5 0.5];
    else
        lim = max(v);
        clim = [-lim lim];
    end
end

function plot_temporal_heatmap(M, title_str, clim, lat_s, lat_label)
    if nargin < 4 || isempty(lat_s)
        lat_s = 1:size(M, 2);
        lat_label = 'RF time bin';
    end
    imagesc(lat_s(:)', 1:size(M, 1), M, clim);
    if exist('othercolor', 'file') == 2
        colormap(gca, flipud(othercolor('RdBu11')));
    end
    colorbar;
    xlabel(lat_label);
    ylabel('Cells');
    title(title_str);
    set(gca, 'FontSize', 14, 'Box', 'off', 'LineWidth', 1.5, 'YDir', 'reverse');
end

function plot_mean_sem_trace(M, col, leg_label, lat_s)
    mu = mean(M, 1, 'omitnan');
    n = sum(isfinite(M), 1);
    se = std(M, 0, 1, 'omitnan') ./ sqrt(max(n, 1));
    if nargin < 4 || isempty(lat_s)
        t = 1:numel(mu);
    else
        t = lat_s(:)';
        t = t(1:numel(mu));
    end
    plot(t, mu, 'Color', col, 'LineWidth', 2.2, 'DisplayName', leg_label);
    fill([t fliplr(t)], [mu + se fliplr(mu - se)], col, ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function lat_s = load_rf_latencies(fov, nT)
    lat_s = [];
    if ~isfield(fov, 'path_rf') || isempty(fov.path_rf) || ~exist(fov.path_rf, 'file')
        return;
    end
    S = load(fov.path_rf);
    rf = [];
    if isfield(S, 'rf')
        rf = S.rf;
    else
        fn = fieldnames(S);
        if numel(fn) == 1
            rf = S.(fn{1});
        end
    end
    if ~isstruct(rf) || ~isfield(rf, 'filter_opt') ...
            || ~isfield(rf.filter_opt, 'latencies') || isempty(rf.filter_opt.latencies)
        return;
    end
    lat = rf.filter_opt.latencies(:);
    if numel(lat) < nT
        warning('filter_opt.latencies (%d) shorter than temporal RF (%d).', numel(lat), nT);
        return;
    end
    lat_s = lat(1:nT);
end

function y = latency_at_bin(lat_s, bins)
    y = nan(size(bins));
    nT = numel(lat_s);
    for k = 1:numel(bins)
        b = bins(k);
        if isfinite(b) && b >= 1 && b <= nT
            y(k) = lat_s(round(b));
        end
    end
end

function [F, lat_s, ok] = load_norm_filter_4d(fov)
    F = [];
    lat_s = [];
    ok = false;
    if ~isfield(fov, 'path_rf') || isempty(fov.path_rf) || ~exist(fov.path_rf, 'file')
        return;
    end
    S = load(fov.path_rf);
    rf = [];
    if isfield(S, 'rf')
        rf = S.rf;
    else
        fn = fieldnames(S);
        if numel(fn) == 1
            rf = S.(fn{1});
        end
    end
    if ~isstruct(rf) || ~isfield(rf, 'filter') || isempty(rf.filter)
        return;
    end
    F = rf.filter;
    if ndims(F) == 5
        F = squeeze(F(:, :, :, 1, :));
    end
    F = squeeze(F);
    if ndims(F) ~= 4
        warning('rf.filter is not neuron x X x Y x time after squeeze.');
        F = [];
        return;
    end
    opt = [];
    if isfield(rf, 'filter_opt')
        opt = rf.filter_opt;
        if isfield(opt, 'latencies')
            lat_s = opt.latencies(:);
        end
    end
    if exist('normalize_filter', 'file') == 2
        F = normalize_filter(F, opt);
    else
        F = F - mean(F(:, :, :, 1:min(10, size(F, 4))), [2 3 4]);
        F = F ./ max(abs(F), [], [2 3 4]);
    end
    ok = true;
end

function [ST, ok] = build_pd_aligned_spatiotemp(F, idx, cells, theta)
    idx = idx(:);
    n = numel(idx);
    ST = [];
    ok = false(n, 1);
    if isempty(F) || n == 0
        return;
    end
    nY = size(F, 2);
    nX = size(F, 3);
    nT = size(F, 4);
    ST = nan(nT, nX, n);
    strip = max(1, round(0.2 * nY)):min(nY, round(0.8 * nY));
    invert_on = invert_on_from_split(F, idx, cells);
    for k = 1:n
        i_cell = idx(k);
        if i_cell < 1 || i_cell > size(F, 1) || ~isfinite(theta(k))
            continue;
        end
        [u, v] = pol2cart(theta(k), 1);
        vol = squeeze(F(i_cell, :, :, :));
        maps = reshape(vol, nY, nX, nT);
        aligned = pd_align_maps(u, v, maps, invert_on(k));
        ST(:, :, k) = squeeze(mean(aligned(strip, :, :), 1, 'omitnan'))';
        ok(k) = any(isfinite(ST(:, :, k)), 'all');
    end
end

function invert_on = invert_on_from_split(F, idx, cells)
    n = numel(idx);
    invert_on = false(n, 1);
    nY = size(F, 2);
    nX = size(F, 3);
    cy = round(nY / 2);
    cx = round(nX / 2);
    hw = 2;
    ry = max(1, cy - hw):min(nY, cy + hw);
    rx = max(1, cx - hw):min(nX, cx + hw);
    t_split = cell_split_times(cells, idx);
    for k = 1:n
        i_cell = idx(k);
        if i_cell < 1 || i_cell > size(F, 1)
            continue;
        end
        t = t_split(k);
        if ~(isfinite(t) && t >= 1 && t <= size(F, 4))
            tr = squeeze(mean(F(i_cell, ry, rx, :), [2 3]));
            [~, t] = max(abs(tr));
        end
        t = max(1, min(size(F, 4), round(t)));
        center_avg = mean(F(i_cell, ry, rx, t), 'all', 'omitnan');
        invert_on(k) = isfinite(center_avg) && center_avg > 0;
    end
end

function aligned = pd_align_maps(u, v, maps, invert_on)
    common = [1; 0];
    ang = atan2(v, u) - atan2(common(2), common(1));
    aligned = nan(size(maps));
    for t = 1:size(maps, 3)
        aligned(:, :, t) = imrotate(maps(:, :, t), rad2deg(ang), 'bilinear', 'crop');
    end
    if invert_on
        aligned = -aligned;
    end
end

function t = cell_split_times(cells, idx)
    t = nan(numel(idx), 1);
    for k = 1:numel(idx)
        c = cells(idx(k));
        if isfield(c, 'split_rf') && isstruct(c.split_rf) ...
                && isfield(c.split_rf, 't') && ~isempty(c.split_rf.t)
            t(k) = c.split_rf.t;
        end
    end
end

function t_peak = spatiotemp_peak_bins(ST)
    n = size(ST, 3);
    t_peak = nan(n, 1);
    cx = round(size(ST, 2) / 2);
    for c = 1:n
        tr = ST(:, cx, c);
        if ~any(isfinite(tr)), continue; end
        [~, t_peak(c)] = max(abs(tr), [], 'omitnan');
    end
end

function A = align_spatiotemp_to_ref(ST, t_peak, t_ref)
    A = nan(size(ST));
    if ~isfinite(t_ref)
        A = ST;
        return;
    end
    nT = size(ST, 1);
    for c = 1:size(ST, 3)
        if ~isfinite(t_peak(c))
            continue;
        end
        shift = round(t_ref - t_peak(c));
        rf_c = ST(:, :, c);
        if shift > 0 && shift < nT
            A(1 + shift:end, :, c) = rf_c(1:end - shift, :);
        elseif shift < 0 && -shift < nT
            A(1:end + shift, :, c) = rf_c(1 - shift:end, :);
        else
            A(:, :, c) = rf_c;
        end
    end
end

function plot_spatiotemp_rf(avg, x, y, clim, ylab, ttl)
    imagesc(x, y, avg, clim);
    axis xy;
    if exist('othercolor', 'file') == 2
        colormap(gca, flipud(othercolor('RdBu11')));
    end
    colorbar;
    xlabel('Position (\mum)');
    ylabel(ylab);
    title(ttl);
    set(gca, 'FontSize', 12, 'Box', 'off', 'LineWidth', 1.2);
end

function theta = cell_theta(c)
    theta = NaN;
    if isfield(c, 'vecTheta') && ~isempty(c.vecTheta) && isfinite(c.vecTheta)
        theta = c.vecTheta;
    elseif isfield(c, 'PDs') && ~isempty(c.PDs) && isfinite(c.PDs)
        theta = c.PDs;
    end
end

function pd = cell_pd(c)
    pd = NaN;
    if isfield(c, 'PDs') && ~isempty(c.PDs) && isfinite(c.PDs)
        pd = c.PDs;
    elseif isfield(c, 'vecTheta') && ~isempty(c.vecTheta) && isfinite(c.vecTheta)
        pd = c.vecTheta;
    end
end

function dsi = cell_dsi(c)
    dsi = NaN;
    if isfield(c, 'DSI') && ~isempty(c.DSI)
        dsi = c.DSI;
    end
end

function spatial = stack_spatial(cells, idx)
    s0 = [];
    for k = 1:numel(idx)
        s0 = cell_spatial(cells(idx(k)));
        if ~isempty(s0)
            break;
        end
    end
    if isempty(s0)
        error('No spatial RF found in this cell set.');
    end
    spatial = nan([size(s0, 1), size(s0, 2), numel(idx)]);
    for k = 1:numel(idx)
        srf = cell_spatial(cells(idx(k)));
        if isempty(srf)
            continue;
        end
        if ~isequal(size(srf), size(s0))
            srf = imresize(srf, size(s0));
        end
        spatial(:, :, k) = srf;
    end
end

function [cent_mm2, mask] = stack_center(cells, idx, spatial, pixelArea_mm2)
    n = numel(idx);
    cent_mm2 = nan(n, 1);
    mask = cell(n, 1);
    for k = 1:n
        m = [];
        c = cells(idx(k));
        srf = spatial(:, :, k);
        if isfield(c, 'gaussian_props') && ~isempty(c.gaussian_props) ...
                && isfield(c.gaussian_props, 'center_mask') ...
                && ~isempty(c.gaussian_props.center_mask)
            m = logical(c.gaussian_props.center_mask);
            if ~isequal(size(m), size(srf))
                m = imresize(m, size(srf), 'nearest');
            end
        end
        if isempty(m) || ~any(m(:))
            m = center_mask_from_spatial(srf);
        end
        mask{k} = m;
        if ~isempty(m) && any(m(:))
            cent_mm2(k) = nnz(m) * pixelArea_mm2;
        end
    end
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

function plot_rf_pair_zoo(spatial_b, spatial_a, cells_b, cells_a, idx_b, idx_a, ...
        clim, tiles_per_fig, n_cols_pair, fig_title, with_pd, mask_b, mask_a, cent_b, cent_a)
    n = numel(idx_b);
    n_figs = ceil(n / tiles_per_fig);
    n_rows = ceil(tiles_per_fig / n_cols_pair);
    if nargin < 11
        with_pd = false;
    end
    if nargin < 12
        mask_b = [];
        mask_a = [];
    end

    for f = 1:n_figs
        i0 = (f - 1) * tiles_per_fig + 1;
        i1 = min(f * tiles_per_fig, n);
        figure('Name', sprintf('%s (%d/%d)', fig_title, f, n_figs));
        tl = tiledlayout(n_rows, n_cols_pair * 2, 'TileSpacing', 'compact', 'Padding', 'compact');

        for k = i0:i1
            dsi_b = cell_dsi(cells_b(idx_b(k)));
            dsi_a = cell_dsi(cells_a(idx_a(k)));
            th_b = cell_theta(cells_b(idx_b(k)));
            th_a = cell_theta(cells_a(idx_a(k)));
            mb = [];
            ma = [];
            if ~isempty(mask_b)
                mb = mask_b{k};
                ma = mask_a{k};
            end

            ttl_b = sprintf('B ROI %d DSI=%.2f', idx_b(k), dsi_b);
            ttl_a = sprintf('A ROI %d DSI=%.2f', idx_a(k), dsi_a);
            if with_pd
                ttl_b = sprintf('%s PD=%.0f°', ttl_b, rad2deg(th_b));
                ttl_a = sprintf('%s PD=%.0f°', ttl_a, rad2deg(th_a));
            end
            if nargin >= 14 && numel(cent_b) >= k && isfinite(cent_b(k))
                ttl_b = sprintf('%s c=%.3f', ttl_b, cent_b(k));
                ttl_a = sprintf('%s c=%.3f', ttl_a, cent_a(k));
            end

            nexttile;
            if with_pd
                plot_spatial_rf(spatial_b(:, :, k), clim, ttl_b, th_b, mb);
            else
                plot_spatial_rf(spatial_b(:, :, k), clim, ttl_b);
            end
            axis image off;

            nexttile;
            if with_pd
                plot_spatial_rf(spatial_a(:, :, k), clim, ttl_a, th_a, ma);
            else
                plot_spatial_rf(spatial_a(:, :, k), clim, ttl_a);
            end
            axis image off;
        end

        title(tl, sprintf('%s | fig %d/%d', fig_title, f, n_figs), 'FontWeight', 'bold');
    end
end

function plot_spatial_rf(srf, clim, ttl, theta, center_mask)
    imagesc(srf, clim);
    axis image;
    title(ttl, 'FontSize', 9);
    try
        colormap(gca, flipud(othercolor('RdBu11')));
    catch
        colormap(gca, parula);
    end
    colorbar;
    hold on;

    if nargin >= 5 && ~isempty(center_mask) && any(center_mask(:))
        m = logical(center_mask);
        if ~isequal(size(m), size(srf))
            m = imresize(m, size(srf), 'nearest');
        end
        contour(double(m), [0.5 0.5], 'r', 'LineWidth', 1.2);
    end

    if nargin >= 4 && ~isempty(theta) && isfinite(theta)
        [nr, nc] = size(srf);
        L = 0.28 * min(nr, nc);
        [dx, dy] = pol2cart(theta, L);
        quiver(nc / 2, nr / 2, dx, dy, 0, 'k', 'LineWidth', 1.8, 'MaxHeadSize', 2);
    end
    hold off;
end


function plot_clustered_heatmap(M, cluster_sorted, clim, n_dir, cols)
    imagesc(M);
    try
      
        colormap(gca, flipud(gray));
%     catch
%         try
%             colormap(gca, flipud(othercolor('RdBu11')));
%         catch
%             colormap(gca, parula);
%         end
    end
    ylabel('cells (clustered)');
    xlabel('frames (dirs concatenated)');
    n_t = size(M, 2) / n_dir;
    hold on;
    if n_t == round(n_t)
        for d = 1:n_dir
            xline((d - 1) * n_t + 0.5, 'k:', 'LineWidth', 0.6);
        end
    end
    ug = unique(cluster_sorted);
    xl = xlim;
    for i = 1:numel(ug)
        i0 = find(cluster_sorted == ug(i), 1, 'first');
        i1 = find(cluster_sorted == ug(i), 1, 'last');
        c = cols(ug(i), :);
        plot([xl(1) xl(1)], [i0 - 0.5, i1 + 0.5], 'Color', c, 'LineWidth', 8);
        if i > 1
            yline(i0 - 0.5, 'k', 'LineWidth', 1.2);
        end
    end
end

function plot_pd_arrows(theta, rho, cluster_id, cols)
    ax = gca;
    parent = ax.Parent;
    tile = [];
    if isprop(ax, 'Layout') && ~isempty(ax.Layout) && isprop(ax.Layout, 'Tile')
        tile = ax.Layout.Tile;
    end
    delete(ax);
    if isa(parent, 'matlab.graphics.layout.TiledChartLayout')
        pax = polaraxes(parent);
        if ~isempty(tile)
            pax.Layout.Tile = tile;
        end
    else
        pax = polaraxes(parent);
    end
    hold(pax, 'on');

    % Fixed 0–1 radius on both panels; rho is DSI (clip negatives).
    for k = 1:numel(theta)
        if ~isfinite(theta(k)) || ~isfinite(rho(k)), continue; end
        cid = cluster_id(k);
        if cid < 1 || cid > size(cols, 1)
            c = [0 0 0];
        else
            c = cols(cid, :);
        end
        r = max(rho(k), 0);
        polarplot(pax, [0 theta(k)], [0 r], 'Color', c, 'LineWidth', 1.3);
    end
    rlim(pax, [0 1]);
    pax.RTick = 0:0.25:1;
end