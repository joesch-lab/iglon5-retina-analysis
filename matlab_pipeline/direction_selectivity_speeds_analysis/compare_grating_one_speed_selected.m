% compare_grating_one_speed_selected.m
% Select DS cells at ONE reference speed, then follow that fixed cohort
% across all grating speeds (no re-filtering).
%
% PD / ND at every speed use the preferred direction from the selection
% speed (same directional axis), applied to that speed's tuning curve.
% DSI at each speed is still the DSI computed at that speed.
%
% Prerequisite: group_data_grating_dff.m (raw) or group_data_grating.m.
%
% Figures:
%   1  cohort size WT vs KO
%   2  DSI vs speed (fixed cohort)
%   2b DSI boxplot per retina × speed (fixed cohort; same style as compare_grating_resp_dff)
%   3  PD vs speed (theta locked to sel_speed)
%   4  ND vs speed (theta locked to sel_speed)
%   5  PD−ND vs speed (theta locked)
%   6  per-retina DSI
%   7  per-retina PD
%   8  per-retina ND
%   9  per-retina PD−ND
%   10–13  DSI, PD, ND, PD−ND divided by slow-speed value (population)
%   14–17  same, per retina
% Stats: per-retina ranksum, retina-level LMM (value ~ genotype*speed + (1|retina)),
%        cell-level LMM (raw and /slow; DSI, PD, ND, PD−ND)

clear;

%% --- paths & labels ---
use_dff_mat = true;

if use_dff_mat
    path_wt = '<DATA_ROOT>/gratings_speed_analysis/wt_grating_data_max_prefnull_dff.mat';
    path_ko = '<DATA_ROOT>/gratings_speed_analysis/ko_grating_data_max_prefnull_dff.mat';
    dff_mode_label = 'raw dF/F';
else
    path_wt = '<DATA_ROOT>/gratings_speed_analysis/wt_grating_data_max_prefnull.mat';
    path_ko = '<DATA_ROOT>/gratings_speed_analysis/ko_grating_data_max_prefnull.mat';
    dff_mode_label = 'normalized DSI/responses';
end

label_wt = 'WT';
label_ko = 'KO';

S_wt = load(path_wt);
dataset_wt = S_wt.dataset;
params = S_wt.params;
grating_speeds = params.grating_speeds;

plot_ko = isfile(path_ko);
if plot_ko
    S_ko = load(path_ko);
    dataset_ko = S_ko.dataset;
else
    dataset_ko = [];
    warning('KO file not found: %s', path_ko);
end

%% --- one-speed selection ---
sel_speed = 1;   % cyc/s — DS defined here; PD/ND axis locked here
DSp_thr = 0.05;
DSI_thr = 0.3;
if isfield(params, 'DSp_thr'), DSp_thr = params.DSp_thr; end

replicate_level = 'retina';
col_wt = [0 0 0];
col_ko = [144 0 0] / 255;
ds_label = sprintf('DSp < %.2g & DSI > %.1g @ %.1g cyc/s', DSp_thr, DSI_thr, sel_speed);
if use_dff_mat
    resp_ylabel = 'raw dF/F (PD/ND from sel. speed)';
else
    resp_ylabel = 'norm. amplitude (PD/ND from sel. speed)';
end

this_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(fileparts(this_dir)), 'downloaded_from_Matlab_Central'));

assert(any(grating_speeds == sel_speed), 'sel_speed must be in grating_speeds');

mask_wt = ds_mask_at_speed(dataset_wt, sel_speed, DSp_thr, DSI_thr);
n_wt = sum(mask_wt);
fprintf('\n%s: %d / %d cells DS @ %.1g cyc/s (%s)\n', ...
    label_wt, n_wt, numel(mask_wt), sel_speed, ds_label);

mask_ko = [];
n_ko = 0;
if plot_ko
    mask_ko = ds_mask_at_speed(dataset_ko, sel_speed, DSp_thr, DSI_thr);
    n_ko = sum(mask_ko);
    fprintf('%s: %d / %d cells DS @ %.1g cyc/s\n', ...
        label_ko, n_ko, numel(mask_ko), sel_speed);
end

%% --- Fig 1: cohort size ---
figure('Name', 'Fixed-cohort size (one-speed DS)');
if plot_ko
    b = bar([n_wt; n_ko]);
    b.FaceColor = 'flat';
    b.CData(1, :) = col_wt;
    b.CData(2, :) = col_ko;
    set(gca, 'XTick', 1:2, 'XTickLabel', {label_wt, label_ko});
else
    b = bar(n_wt);
    b.FaceColor = col_wt;
    set(gca, 'XTick', 1, 'XTickLabel', {label_wt});
end
ylabel('Cell count');
title(sprintf('DSGC cohort | %s', ds_label));
style_axes();

%% --- Fig 2: DSI vs speed (fixed cells) ---
figure('Name', 'DSI vs speed — fixed one-speed cohort');
hold on;
plot_cohort_dsi_tuning(dataset_wt, grating_speeds, mask_wt, col_wt, '-', ...
    sprintf('%s (n=%d)', label_wt, n_wt));
if plot_ko
    plot_cohort_dsi_tuning(dataset_ko, grating_speeds, mask_ko, col_ko, '-', ...
        sprintf('%s (n=%d)', label_ko, n_ko));
end
xlabel('Grating speed (cyc/s)'); ylabel('Mean DSI');
title(sprintf('Same cells (DS @ %.1g) | %s', sel_speed, dff_mode_label));
legend('Location', 'best'); style_axes(); hold off;

%% --- Fig 2b: DSI boxplot per retina (fixed cohort) ---
mean_wt_dsi = retina_tuning_matrix(dataset_wt, grating_speeds, mask_wt, ...
    replicate_level, 'dsi', sel_speed);
if plot_ko
    mean_ko_dsi = retina_tuning_matrix(dataset_ko, grating_speeds, mask_ko, ...
        replicate_level, 'dsi', sel_speed);
    [data_all, group_speed, group_geno, x_pos] = build_boxplot_vectors( ...
        mean_wt_dsi, grating_speeds, label_wt, mean_ko_dsi, label_ko);
else
    [data_all, group_speed, group_geno, x_pos] = build_boxplot_vectors( ...
        mean_wt_dsi, grating_speeds, label_wt);
end

figure('Name', sprintf('Mean DSI per %s by speed — fixed cohort', replicate_level));
boxplot(data_all, {group_speed, group_geno}, ...
    'factorseparator', 1, 'Colors', 'k', 'Symbol', '');
hold on;
idx_wt = strcmp(group_geno, label_wt);
idx_ko = strcmp(group_geno, label_ko);
scatter(x_pos(idx_wt) + (rand(sum(idx_wt), 1) - 0.5) * 0.15, data_all(idx_wt), ...
    40, col_wt, 'filled', 'MarkerFaceAlpha', 0.7);
if any(idx_ko)
    scatter(x_pos(idx_ko) + (rand(sum(idx_ko), 1) - 0.5) * 0.15, data_all(idx_ko), ...
        40, col_ko, 'filled', 'MarkerFaceAlpha', 0.7);
end
ylabel(sprintf('Mean DSI per %s (%s)', replicate_level, ds_label));
xlabel('Speed (cyc/s) × genotype');
title(sprintf('Same cells (DS @ %.1g) | %s', sel_speed, dff_mode_label));
style_axes();
hold off;

%% --- Fig 3: PD (theta locked) ---
figure('Name', 'PD vs speed — theta locked to selection speed');
hold on;
plot_cohort_pdnd_tuning(dataset_wt, grating_speeds, mask_wt, sel_speed, 'pd', ...
    col_wt, '-', sprintf('%s PD (n=%d)', label_wt, n_wt));
if plot_ko
    plot_cohort_pdnd_tuning(dataset_ko, grating_speeds, mask_ko, sel_speed, 'pd', ...
        col_ko, '-', sprintf('%s PD (n=%d)', label_ko, n_ko));
end
xlabel('Grating speed (cyc/s)'); ylabel(resp_ylabel);
title(sprintf('PD from theta @ %.1g cyc/s', sel_speed));
legend('Location', 'best'); style_axes(); hold off;

%% --- Fig 4: ND (theta locked) ---
figure('Name', 'ND vs speed — theta locked to selection speed');
hold on;
plot_cohort_pdnd_tuning(dataset_wt, grating_speeds, mask_wt, sel_speed, 'nd', ...
    col_wt, '-', sprintf('%s ND (n=%d)', label_wt, n_wt));
if plot_ko
    plot_cohort_pdnd_tuning(dataset_ko, grating_speeds, mask_ko, sel_speed, 'nd', ...
        col_ko, '-', sprintf('%s ND (n=%d)', label_ko, n_ko));
end
xlabel('Grating speed (cyc/s)'); ylabel(resp_ylabel);
title(sprintf('ND = PD+180° from theta @ %.1g cyc/s', sel_speed));
legend('Location', 'best'); style_axes(); hold off;

%% --- Fig 5: PD−ND (theta locked) ---
figure('Name', 'PD−ND vs speed — theta locked to selection speed');
hold on;
plot_cohort_pdnd_tuning(dataset_wt, grating_speeds, mask_wt, sel_speed, 'pdnd', ...
    col_wt, '-', sprintf('%s PD−ND (n=%d)', label_wt, n_wt));
if plot_ko
    plot_cohort_pdnd_tuning(dataset_ko, grating_speeds, mask_ko, sel_speed, 'pdnd', ...
        col_ko, '-', sprintf('%s PD−ND (n=%d)', label_ko, n_ko));
end
xlabel('Grating speed (cyc/s)'); ylabel(resp_ylabel);
title(sprintf('PD − ND | theta @ %.1g cyc/s', sel_speed));
legend('Location', 'best');
yline(0, 'k:', 'HandleVisibility', 'off');
style_axes(); hold off;

%% --- Fig 6: per-retina DSI ---
figure('Name', sprintf('Per-%s DSI — fixed cohort', replicate_level));
hold on;
plot_retina_metric(dataset_wt, grating_speeds, mask_wt, sel_speed, col_wt, '-', 'o', ...
    sprintf('%s (n=%d)', label_wt, n_wt), replicate_level, 'dsi');
if plot_ko
    plot_retina_metric(dataset_ko, grating_speeds, mask_ko, sel_speed, col_ko, '-', 'o', ...
        sprintf('%s (n=%d)', label_ko, n_ko), replicate_level, 'dsi');
end
xlabel('Grating speed (cyc/s)'); ylabel(sprintf('Mean DSI per %s', replicate_level));
title(sprintf('Per-%s DSI | %s', replicate_level, ds_label));
legend('Location', 'best'); style_axes(); hold off;

%% --- Fig 7: per-retina PD ---
figure('Name', sprintf('Per-%s PD — theta locked', replicate_level));
hold on;
plot_retina_metric(dataset_wt, grating_speeds, mask_wt, sel_speed, col_wt, '-', 'o', ...
    sprintf('%s PD', label_wt), replicate_level, 'pd');
if plot_ko
    plot_retina_metric(dataset_ko, grating_speeds, mask_ko, sel_speed, col_ko, '-', 'o', ...
        sprintf('%s PD', label_ko), replicate_level, 'pd');
end
xlabel('Grating speed (cyc/s)'); ylabel(resp_ylabel);
title(sprintf('Per-%s PD | theta @ %.1g', replicate_level, sel_speed));
legend('Location', 'best'); style_axes(); hold off;

%% --- Fig 8: per-retina ND ---
figure('Name', sprintf('Per-%s ND — theta locked', replicate_level));
hold on;
plot_retina_metric(dataset_wt, grating_speeds, mask_wt, sel_speed, col_wt, '-', 'o', ...
    sprintf('%s ND', label_wt), replicate_level, 'nd');
if plot_ko
    plot_retina_metric(dataset_ko, grating_speeds, mask_ko, sel_speed, col_ko, '-', 'o', ...
        sprintf('%s ND', label_ko), replicate_level, 'nd');
end
xlabel('Grating speed (cyc/s)'); ylabel(resp_ylabel);
title(sprintf('Per-%s ND | theta @ %.1g', replicate_level, sel_speed));
legend('Location', 'best'); style_axes(); hold off;

%% --- Fig 9: per-retina PD−ND ---
figure('Name', sprintf('Per-%s PD−ND — theta locked', replicate_level));
hold on;
plot_retina_metric(dataset_wt, grating_speeds, mask_wt, sel_speed, col_wt, '-', 'o', ...
    sprintf('%s PD−ND', label_wt), replicate_level, 'pdnd');
if plot_ko
    plot_retina_metric(dataset_ko, grating_speeds, mask_ko, sel_speed, col_ko, '-', 'o', ...
        sprintf('%s PD−ND', label_ko), replicate_level, 'pdnd');
end
xlabel('Grating speed (cyc/s)'); ylabel(resp_ylabel);
title(sprintf('Per-%s PD − ND | theta @ %.1g', replicate_level, sel_speed));
legend('Location', 'best');
yline(0, 'k:', 'HandleVisibility', 'off');
style_axes(); hold off;

%% --- Figs 10–13: DSI / PD / ND / PD−ND divided by slow-speed value ---
norm_ref_speed = min(grating_speeds);
assert(any(abs(grating_speeds - norm_ref_speed) < 1e-9), ...
    'slow speed (min grating_speeds) must be in grating_speeds');
norm_metrics = {'dsi', 'pd', 'nd', 'pdnd'};

for im = 1:numel(norm_metrics)
    m = norm_metrics{im};
    figure('Name', sprintf('%s / slow — fixed cohort', metric_label(m)));
    hold on;
    plot_cohort_norm_tuning(dataset_wt, grating_speeds, mask_wt, sel_speed, m, ...
        norm_ref_speed, col_wt, '-', sprintf('%s (n=%d)', label_wt, n_wt));
    if plot_ko
        plot_cohort_norm_tuning(dataset_ko, grating_speeds, mask_ko, sel_speed, m, ...
            norm_ref_speed, col_ko, '-', sprintf('%s (n=%d)', label_ko, n_ko));
    end
    xlabel('Grating speed (cyc/s)');
    ylabel(sprintf('%s / %s @ %.1g cyc/s', metric_label(m), metric_label(m), norm_ref_speed));
    title(sprintf('Same cells (DS @ %.1g) | divided by %.1g cyc/s', sel_speed, norm_ref_speed));
    legend('Location', 'best');
    yline(1, 'k:', 'HandleVisibility', 'off');
    style_axes(); hold off;
end

%% --- Figs 14–17: per-retina DSI / PD / ND / PD−ND divided by slow speed ---
for im = 1:numel(norm_metrics)
    m = norm_metrics{im};
    figure('Name', sprintf('Per-%s %s / slow — fixed cohort', replicate_level, metric_label(m)));
    hold on;
    plot_retina_metric_norm(dataset_wt, grating_speeds, mask_wt, sel_speed, ...
        col_wt, '-', 'o', sprintf('%s', label_wt), replicate_level, m, norm_ref_speed);
    if plot_ko
        plot_retina_metric_norm(dataset_ko, grating_speeds, mask_ko, sel_speed, ...
            col_ko, '-', 'o', sprintf('%s', label_ko), replicate_level, m, norm_ref_speed);
    end
    xlabel('Grating speed (cyc/s)');
    ylabel(sprintf('%s / %s @ %.1g cyc/s', metric_label(m), metric_label(m), norm_ref_speed));
    title(sprintf('Per-%s %s | divided by %.1g cyc/s', replicate_level, metric_label(m), norm_ref_speed));
    legend('Location', 'best');
    yline(1, 'k:', 'HandleVisibility', 'off');
    style_axes(); hold off;
end

%% --- Stats: per-retina ranksum WT vs KO ---
if plot_ko
    for metric = {'dsi', 'pd', 'nd', 'pdnd'}
        m = metric{1};
        fprintf('\n=== Per-%s ranksum WT vs KO (%s, theta locked @ %.1g) ===\n', ...
            replicate_level, metric_label(m), sel_speed);
        T = table('Size', [0 4], ...
            'VariableTypes', {'double', 'double', 'double', 'double'}, ...
            'VariableNames', {'speed_cycs', 'n_wt', 'n_ko', 'p'});
        for s = 1:numel(grating_speeds)
            x_wt = retina_mean_metric(dataset_wt, grating_speeds(s), mask_wt, ...
                replicate_level, m, sel_speed);
            x_ko = retina_mean_metric(dataset_ko, grating_speeds(s), mask_ko, ...
                replicate_level, m, sel_speed);
            x_wt = x_wt(isfinite(x_wt));
            x_ko = x_ko(isfinite(x_ko));
            T = [T; {grating_speeds(s), numel(x_wt), numel(x_ko), ranksum_safe(x_wt, x_ko)}]; %#ok<AGROW>
        end
        print_ranksum_table(T, {'speed_cycs'}, sprintf('WT vs KO (%s)', metric_label(m)), {'n_wt', 'n_ko'});
    end

    fprintf('\n=== Retina-level LMM: value ~ genotype*speed + (1|%s) ===\n', replicate_level);
    for metric = {'dsi', 'pd', 'nd', 'pdnd'}
        m = metric{1};
        T_ret = build_retina_long(dataset_wt, dataset_ko, grating_speeds, ...
            mask_wt, mask_ko, label_wt, label_ko, replicate_level, m, sel_speed);
        run_retina_lme(T_ret, metric_label(m), label_wt, label_ko, replicate_level);
    end

    fprintf('\n=== Cell-level LMM: WT vs KO | DS @ %.1g | clustered by %s ===\n', ...
        sel_speed, replicate_level);
    for metric = {'dsi', 'pd', 'nd', 'pdnd'}
        m = metric{1};
        T_cell = build_cell_long(dataset_wt, dataset_ko, grating_speeds, ...
            mask_wt, mask_ko, label_wt, label_ko, replicate_level, m, sel_speed);
        run_cell_lme(T_cell, metric_label(m), label_wt, label_ko);
        run_per_speed_lme(T_cell, grating_speeds, metric_label(m), label_wt, label_ko);
    end

    fprintf('\n=== Per-%s ranksum WT vs KO (cell-wise / %.1g cyc/s; skip ref speed) ===\n', ...
        replicate_level, norm_ref_speed);
    for im = 1:numel(norm_metrics)
        m = norm_metrics{im};
        fprintf('\n=== Per-%s ranksum WT vs KO (%s / slow, theta locked @ %.1g) ===\n', ...
            replicate_level, metric_label(m), sel_speed);
        T = table('Size', [0 4], ...
            'VariableTypes', {'double', 'double', 'double', 'double'}, ...
            'VariableNames', {'speed_cycs', 'n_wt', 'n_ko', 'p'});
        M_wt = retina_tuning_matrix_cellnorm(dataset_wt, grating_speeds, mask_wt, ...
            replicate_level, m, sel_speed, norm_ref_speed);
        M_ko = retina_tuning_matrix_cellnorm(dataset_ko, grating_speeds, mask_ko, ...
            replicate_level, m, sel_speed, norm_ref_speed);
        for s = 1:numel(grating_speeds)
            if abs(grating_speeds(s) - norm_ref_speed) < 1e-9
                continue;
            end
            x_wt = M_wt(:, s);
            x_ko = M_ko(:, s);
            x_wt = x_wt(isfinite(x_wt));
            x_ko = x_ko(isfinite(x_ko));
            T = [T; {grating_speeds(s), numel(x_wt), numel(x_ko), ranksum_safe(x_wt, x_ko)}]; %#ok<AGROW>
        end
        print_ranksum_table(T, {'speed_cycs'}, ...
            sprintf('WT vs KO (%s / %.1g cyc/s)', metric_label(m), norm_ref_speed), {'n_wt', 'n_ko'});
    end

    fprintf('\n=== Retina-level LMM: / %.1g cyc/s (ref speed omitted) ===\n', norm_ref_speed);
    for im = 1:numel(norm_metrics)
        m = norm_metrics{im};
        T_ret = build_retina_long_norm(dataset_wt, dataset_ko, grating_speeds, ...
            mask_wt, mask_ko, label_wt, label_ko, replicate_level, m, sel_speed, ...
            norm_ref_speed);
        T_ret = drop_speed_rows(T_ret, norm_ref_speed);
        run_retina_lme(T_ret, sprintf('%s / %.1g cyc/s', metric_label(m), norm_ref_speed), ...
            label_wt, label_ko, replicate_level);
    end

    fprintf('\n=== Cell-level LMM: WT vs KO | DS @ %.1g | / %.1g cyc/s (ref speed omitted) ===\n', ...
        sel_speed, norm_ref_speed);
    speeds_norm = grating_speeds(abs(grating_speeds - norm_ref_speed) > 1e-9);
    for im = 1:numel(norm_metrics)
        m = norm_metrics{im};
        T_cell = build_cell_long_norm(dataset_wt, dataset_ko, grating_speeds, ...
            mask_wt, mask_ko, label_wt, label_ko, replicate_level, m, sel_speed, ...
            norm_ref_speed);
        T_cell = drop_speed_rows(T_cell, norm_ref_speed);
        run_cell_lme(T_cell, sprintf('%s / %.1g cyc/s', metric_label(m), norm_ref_speed), ...
            label_wt, label_ko);
        run_per_speed_lme(T_cell, speeds_norm, ...
            sprintf('%s / %.1g cyc/s', metric_label(m), norm_ref_speed), label_wt, label_ko);
    end
end

fprintf('\nDone. Cohort = DS @ %.1g cyc/s; PD/ND axis locked to that speed.\n', sel_speed);

%% ===================== local functions =====================

function mask = ds_mask_at_speed(dataset, speed, dsp_thr, dsi_thr)
    tag = speed_to_tag(speed);
    dsi = dataset.(['DSI_grating_' tag])(:);
    dsp = dataset.(['DSp_grating_'  tag])(:);
    mask = dsp < dsp_thr & dsi > dsi_thr & isfinite(dsi) & isfinite(dsp);
end

function plot_cohort_dsi_tuning(dataset, speeds, cell_mask, col, ls, leg_label)
    mu = nan(size(speeds));
    se = nan(size(speeds));
    for s = 1:numel(speeds)
        v = get_dsi_values(dataset, speeds(s), cell_mask);
        mu(s) = mean(v, 'omitnan');
        se(s) = std(v, 'omitnan') / sqrt(max(numel(v), 1));
    end
    errorbar(speeds, mu, se, 'Color', col, 'LineStyle', ls, 'LineWidth', 2.2, ...
        'Marker', 'o', 'CapSize', 8, 'DisplayName', leg_label);
end

function plot_cohort_pdnd_tuning(dataset, speeds, cell_mask, sel_speed, metric, col, ls, leg_label)
    mu = nan(size(speeds));
    se = nan(size(speeds));
    for s = 1:numel(speeds)
        v = collect_pdnd_locked(dataset, speeds(s), cell_mask, sel_speed, metric);
        mu(s) = mean(v, 'omitnan');
        se(s) = std(v, 'omitnan') / sqrt(max(numel(v), 1));
    end
    errorbar(speeds, mu, se, 'Color', col, 'LineStyle', ls, 'LineWidth', 2.2, ...
        'Marker', 'o', 'CapSize', 8, 'DisplayName', leg_label);
end

function plot_cohort_norm_tuning(dataset, speeds, cell_mask, sel_speed, metric, ...
        ref_speed, col, ls, leg_label)
    idx = find(cell_mask);
    V = nan(numel(idx), numel(speeds));
    for k = 1:numel(idx)
        for s = 1:numel(speeds)
            V(k, s) = cell_metric_locked(dataset, idx(k), speeds(s), metric, sel_speed);
        end
    end
    i_ref = find(abs(speeds - ref_speed) < 1e-9, 1);
    ref = V(:, i_ref);
    ok = isfinite(ref) & (abs(ref) > 1e-6);
    Vn = V(ok, :) ./ ref(ok);
    mu = mean(Vn, 1, 'omitnan');
    se = nan(1, numel(speeds));
    for s = 1:numel(speeds)
        v = Vn(:, s);
        v = v(isfinite(v));
        se(s) = std(v, 'omitnan') / sqrt(max(numel(v), 1));
    end
    errorbar(speeds, mu, se, 'Color', col, 'LineStyle', ls, 'LineWidth', 2.2, ...
        'Marker', 'o', 'CapSize', 8, 'DisplayName', leg_label);
end

function plot_retina_metric_norm(dataset, speeds, cell_mask, sel_speed, col, ls, marker, ...
        leg_label, level, metric, ref_speed)
    M = retina_tuning_matrix_cellnorm(dataset, speeds, cell_mask, level, metric, sel_speed, ref_speed);
    for r = 1:size(M, 1)
        if ~any(isfinite(M(r, :))), continue; end
        plot(speeds, M(r, :), 'Color', [col 0.12], 'LineStyle', ls, ...
            'LineWidth', 0.8, 'HandleVisibility', 'off');
    end
    mu = mean(M, 1, 'omitnan');
    se = nan(size(speeds));
    for s = 1:numel(speeds)
        se(s) = std(M(:, s), 'omitnan') / sqrt(max(sum(isfinite(M(:, s))), 1));
    end
    errorbar(speeds, mu, se, 'Color', col, 'LineStyle', ls, ...
        'LineWidth', 2.2, 'Marker', marker, 'CapSize', 8, 'DisplayName', leg_label);
end

function M = retina_tuning_matrix_cellnorm(dataset, speeds, cell_mask, level, metric, sel_speed, ref_speed)
    idx = find(cell_mask);
    n = numel(idx);
    nSpd = numel(speeds);
    V = nan(n, nSpd);
    for k = 1:n
        for s = 1:nSpd
            V(k, s) = cell_metric_locked(dataset, idx(k), speeds(s), metric, sel_speed);
        end
    end
    i_ref = find(abs(speeds - ref_speed) < 1e-9, 1);
    ref = V(:, i_ref);
    ok = isfinite(ref) & (abs(ref) > 1e-6);
    Vn = nan(size(V));
    Vn(ok, :) = V(ok, :) ./ ref(ok);

    all_rep = get_replicate_ids(dataset, level);
    all_rep(all_rep == "" | all_rep == "NaN") = missing;
    rep_cell = all_rep(idx);
    u_rep = unique(all_rep, 'stable');
    u_rep = u_rep(~ismissing(u_rep));
    M = nan(numel(u_rep), nSpd);
    for r = 1:numel(u_rep)
        keep = rep_cell == u_rep(r);
        if ~any(keep), continue; end
        M(r, :) = mean(Vn(keep, :), 1, 'omitnan');
    end
end

function plot_retina_metric(dataset, speeds, cell_mask, sel_speed, col, ls, marker, ...
        leg_label, level, metric)
    M = retina_tuning_matrix(dataset, speeds, cell_mask, level, metric, sel_speed);
    for r = 1:size(M, 1)
        if ~any(isfinite(M(r, :))), continue; end
        plot(speeds, M(r, :), 'Color', [col 0.12], 'LineStyle', ls, ...
            'LineWidth', 0.8, 'HandleVisibility', 'off');
    end
    mu = mean(M, 1, 'omitnan');
    se = nan(size(speeds));
    for s = 1:numel(speeds)
        se(s) = std(M(:, s), 'omitnan') / sqrt(max(sum(isfinite(M(:, s))), 1));
    end
    errorbar(speeds, mu, se, 'Color', col, 'LineStyle', ls, ...
        'LineWidth', 2.2, 'Marker', marker, 'CapSize', 8, 'DisplayName', leg_label);
end

function M = retina_tuning_matrix(dataset, speeds, cell_mask, level, metric, sel_speed)
    nSpd = numel(speeds);
    nRep = 0;
    for s = 1:nSpd
        v = retina_mean_metric(dataset, speeds(s), cell_mask, level, metric, sel_speed);
        if s == 1
            nRep = numel(v);
            M = nan(nRep, nSpd);
        end
        M(:, s) = v;
    end
end

function mu_rep = retina_mean_metric(dataset, speed, cell_mask, level, metric, sel_speed)
    rep_ids = get_replicate_ids(dataset, level);
    rep_ids(rep_ids == "" | rep_ids == "NaN") = missing;
    u_rep = unique(rep_ids, 'stable');
    u_rep = u_rep(~ismissing(u_rep));
    mu_rep = nan(numel(u_rep), 1);

    switch lower(metric)
        case 'dsi'
            tag = speed_to_tag(speed);
            vals = dataset.(['DSI_grating_' tag])(:);
            for r = 1:numel(u_rep)
                v = vals(cell_mask & rep_ids == u_rep(r));
                mu_rep(r) = mean(v(isfinite(v)), 'omitnan');
            end
        case {'pd', 'nd', 'pdnd'}
            for r = 1:numel(u_rep)
                idx_mask = cell_mask & rep_ids == u_rep(r);
                v = collect_pdnd_locked(dataset, speed, idx_mask, sel_speed, metric);
                mu_rep(r) = mean(v, 'omitnan');
            end
        otherwise
            error('metric must be dsi, pd, nd, or pdnd');
        end
end

function v = get_dsi_values(dataset, speed, cell_mask)
    tag = speed_to_tag(speed);
    dsi = dataset.(['DSI_grating_' tag])(:);
    v = dsi(cell_mask);
    v = v(isfinite(v));
end

function v = collect_pdnd_locked(dataset, speed, cell_mask, sel_speed, metric)
    tag = speed_to_tag(speed);
    tag_sel = speed_to_tag(sel_speed);
    resp_cell = dataset.(['mean_grating_resp_' tag]);
    theta_sel = dataset.(['theta_grating_' tag_sel])(:);
    idx = find(cell_mask);
    v = nan(numel(idx), 1);
    for k = 1:numel(idx)
        i = idx(k);
        if strcmpi(metric, 'pd')
            v(k) = pd_response_at_theta(resp_cell{i}, theta_sel(i));
        elseif strcmpi(metric, 'nd')
            v(k) = nd_response_at_theta(resp_cell{i}, theta_sel(i));
        else
            pd = pd_response_at_theta(resp_cell{i}, theta_sel(i));
            nd = nd_response_at_theta(resp_cell{i}, theta_sel(i));
            if isfinite(pd) && isfinite(nd)
                v(k) = pd - nd;
            end
        end
    end
    v = v(isfinite(v));
end

function y = pd_response_at_theta(resp_row, theta)
    if isempty(resp_row) || ~isfinite(theta)
        y = NaN;
        return;
    end
    r = resp_row(:)';
    angles = direction_angles(numel(r));
    th = mod(theta, 2 * pi);
    [~, idx] = min(abs(angle(exp(1i * (angles - th)))));
    y = r(idx);
end

function y = nd_response_at_theta(resp_row, theta)
    if isempty(resp_row) || ~isfinite(theta)
        y = NaN;
        return;
    end
    r = resp_row(:)';
    angles = direction_angles(numel(r));
    th_nd = mod(theta + pi, 2 * pi);
    [~, idx] = min(abs(angle(exp(1i * (angles - th_nd)))));
    y = r(idx);
end

function y = cell_metric_locked(dataset, cell_idx, speed, metric, sel_speed)
    tag = speed_to_tag(speed);
    switch lower(metric)
        case 'dsi'
            y = dataset.(['DSI_grating_' tag])(cell_idx);
        case 'pd'
            resp_cell = dataset.(['mean_grating_resp_' tag]);
            theta = dataset.(['theta_grating_' speed_to_tag(sel_speed)])(cell_idx);
            y = pd_response_at_theta(resp_cell{cell_idx}, theta);
        case 'nd'
            resp_cell = dataset.(['mean_grating_resp_' tag]);
            theta = dataset.(['theta_grating_' speed_to_tag(sel_speed)])(cell_idx);
            y = nd_response_at_theta(resp_cell{cell_idx}, theta);
        case 'pdnd'
            resp_cell = dataset.(['mean_grating_resp_' tag]);
            theta = dataset.(['theta_grating_' speed_to_tag(sel_speed)])(cell_idx);
            pd = pd_response_at_theta(resp_cell{cell_idx}, theta);
            nd = nd_response_at_theta(resp_cell{cell_idx}, theta);
            if isfinite(pd) && isfinite(nd)
                y = pd - nd;
            else
                y = NaN;
            end
        otherwise
            error('metric must be dsi, pd, nd, or pdnd');
    end
end

function T = build_cell_long(dataset_wt, dataset_ko, speeds, mask_wt, mask_ko, ...
        label_wt, label_ko, replicate_level, metric, sel_speed)

    datasets = {dataset_wt, dataset_ko};
    labels = {label_wt, label_ko};
    masks = {mask_wt, mask_ko};

    val = [];
    speed_vals = [];
    genotype_vals = strings(0, 1);
    replicate_vals = strings(0, 1);
    cell_vals = strings(0, 1);

    for g = 1:2
        D = datasets{g};
        cell_mask = masks{g}(:);
        n = numel(D.FOV_id);
        rep_ids = get_replicate_ids(D, replicate_level);
        rep_ids(rep_ids == "" | rep_ids == "NaN") = missing;

        for i = 1:n
            if ~cell_mask(i)
                continue;
            end
            cell_id = string(rep_ids(i)) + "_" + string(D.FOV_id{i}) + "_c" + i;
            for s = 1:numel(speeds)
                y = cell_metric_locked(D, i, speeds(s), metric, sel_speed);
                if ~isfinite(y)
                    continue;
                end
                val(end + 1, 1) = y; %#ok<AGROW>
                speed_vals(end + 1, 1) = speeds(s); %#ok<AGROW>
                genotype_vals(end + 1, 1) = string(labels{g}); %#ok<AGROW>
                replicate_vals(end + 1, 1) = string(rep_ids(i)); %#ok<AGROW>
                cell_vals(end + 1, 1) = cell_id; %#ok<AGROW>
            end
        end
    end

    T = table(val, speed_vals, genotype_vals, replicate_vals, cell_vals, ...
        'VariableNames', {'value', 'speed', 'genotype', 'replicate_id', 'cell_id'});
    T = T(isfinite(T.value) & ~ismissing(T.replicate_id), :);
    T.genotype = categorical(T.genotype, {label_wt, label_ko});
    T.speed = categorical(T.speed);
    T.replicate_id = categorical(T.replicate_id);
    T.cell_id = categorical(T.cell_id);
end

function T = build_cell_long_norm(dataset_wt, dataset_ko, speeds, mask_wt, mask_ko, ...
        label_wt, label_ko, replicate_level, metric, sel_speed, ref_speed)

    datasets = {dataset_wt, dataset_ko};
    labels = {label_wt, label_ko};
    masks = {mask_wt, mask_ko};

    val = [];
    speed_vals = [];
    genotype_vals = strings(0, 1);
    replicate_vals = strings(0, 1);
    cell_vals = strings(0, 1);

    for g = 1:2
        D = datasets{g};
        cell_mask = masks{g}(:);
        n = numel(D.FOV_id);
        rep_ids = get_replicate_ids(D, replicate_level);
        rep_ids(rep_ids == "" | rep_ids == "NaN") = missing;

        for i = 1:n
            if ~cell_mask(i)
                continue;
            end
            y_ref = cell_metric_locked(D, i, ref_speed, metric, sel_speed);
            if ~isfinite(y_ref) || abs(y_ref) <= 1e-6
                continue;
            end
            cell_id = string(rep_ids(i)) + "_" + string(D.FOV_id{i}) + "_c" + i;
            for s = 1:numel(speeds)
                y = cell_metric_locked(D, i, speeds(s), metric, sel_speed);
                if ~isfinite(y)
                    continue;
                end
                val(end + 1, 1) = y / y_ref; %#ok<AGROW>
                speed_vals(end + 1, 1) = speeds(s); %#ok<AGROW>
                genotype_vals(end + 1, 1) = string(labels{g}); %#ok<AGROW>
                replicate_vals(end + 1, 1) = string(rep_ids(i)); %#ok<AGROW>
                cell_vals(end + 1, 1) = cell_id; %#ok<AGROW>
            end
        end
    end

    T = table(val, speed_vals, genotype_vals, replicate_vals, cell_vals, ...
        'VariableNames', {'value', 'speed', 'genotype', 'replicate_id', 'cell_id'});
    T = T(isfinite(T.value) & ~ismissing(T.replicate_id), :);
    T.genotype = categorical(T.genotype, {label_wt, label_ko});
    T.speed = categorical(T.speed);
    T.replicate_id = categorical(T.replicate_id);
    T.cell_id = categorical(T.cell_id);
end

function T = drop_speed_rows(T, ref_speed)
    if isempty(T)
        return;
    end
    spd = double(string(T.speed));
    T = T(abs(spd - ref_speed) > 1e-9, :);
    if iscategorical(T.speed)
        T.speed = removecats(T.speed);
    end
end

function ids = unique_replicate_ids(dataset, level)
    rep_ids = get_replicate_ids(dataset, level);
    rep_ids(rep_ids == "" | rep_ids == "NaN") = missing;
    ids = unique(rep_ids, 'stable');
    ids = ids(~ismissing(ids));
end

function T = build_retina_long(dataset_wt, dataset_ko, speeds, mask_wt, mask_ko, ...
        label_wt, label_ko, replicate_level, metric, sel_speed)

    datasets = {dataset_wt, dataset_ko};
    labels = {label_wt, label_ko};
    masks = {mask_wt, mask_ko};

    val = [];
    speed_vals = [];
    genotype_vals = strings(0, 1);
    replicate_vals = strings(0, 1);

    for g = 1:2
        D = datasets{g};
        M = retina_tuning_matrix(D, speeds, masks{g}, replicate_level, metric, sel_speed);
        u_rep = unique_replicate_ids(D, replicate_level);
        for r = 1:size(M, 1)
            rid = string(labels{g}) + "_" + string(u_rep(r));
            for s = 1:numel(speeds)
                y = M(r, s);
                if ~isfinite(y)
                    continue;
                end
                val(end + 1, 1) = y; %#ok<AGROW>
                speed_vals(end + 1, 1) = speeds(s); %#ok<AGROW>
                genotype_vals(end + 1, 1) = string(labels{g}); %#ok<AGROW>
                replicate_vals(end + 1, 1) = rid; %#ok<AGROW>
            end
        end
    end

    T = table(val, speed_vals, genotype_vals, replicate_vals, ...
        'VariableNames', {'value', 'speed', 'genotype', 'replicate_id'});
    T.genotype = categorical(T.genotype, {label_wt, label_ko});
    T.speed = categorical(T.speed);
    T.replicate_id = categorical(T.replicate_id);
end

function T = build_retina_long_norm(dataset_wt, dataset_ko, speeds, mask_wt, mask_ko, ...
        label_wt, label_ko, replicate_level, metric, sel_speed, ref_speed)

    datasets = {dataset_wt, dataset_ko};
    labels = {label_wt, label_ko};
    masks = {mask_wt, mask_ko};

    val = [];
    speed_vals = [];
    genotype_vals = strings(0, 1);
    replicate_vals = strings(0, 1);

    for g = 1:2
        D = datasets{g};
        M = retina_tuning_matrix_cellnorm(D, speeds, masks{g}, replicate_level, ...
            metric, sel_speed, ref_speed);
        u_rep = unique_replicate_ids(D, replicate_level);
        for r = 1:size(M, 1)
            rid = string(labels{g}) + "_" + string(u_rep(r));
            for s = 1:numel(speeds)
                y = M(r, s);
                if ~isfinite(y)
                    continue;
                end
                val(end + 1, 1) = y; %#ok<AGROW>
                speed_vals(end + 1, 1) = speeds(s); %#ok<AGROW>
                genotype_vals(end + 1, 1) = string(labels{g}); %#ok<AGROW>
                replicate_vals(end + 1, 1) = rid; %#ok<AGROW>
            end
        end
    end

    T = table(val, speed_vals, genotype_vals, replicate_vals, ...
        'VariableNames', {'value', 'speed', 'genotype', 'replicate_id'});
    T.genotype = categorical(T.genotype, {label_wt, label_ko});
    T.speed = categorical(T.speed);
    T.replicate_id = categorical(T.replicate_id);
end

function run_retina_lme(T, outcome_label, label_wt, label_ko, replicate_level)
    fprintf('\n  [%s] retina-level LMM\n', outcome_label);
    if isempty(T) || height(T) < 8
        warning('Too few observations for retina-level LMM (%s).', outcome_label);
        return;
    end
    geno = string(T.genotype);
    n_wt = numel(unique(T.replicate_id(geno == string(label_wt))));
    n_ko = numel(unique(T.replicate_id(geno == string(label_ko))));
    fprintf('  n rows = %d | %s %ss = %d | %s %ss = %d\n', ...
        height(T), label_wt, replicate_level, n_wt, label_ko, replicate_level, n_ko);
    if n_wt < 2 || n_ko < 2 || exist('fitlme', 'file') ~= 2
        warning('Skipping retina-level LMM for %s.', outcome_label);
        return;
    end
    formula = 'value ~ genotype*speed + (1|replicate_id)';
    fprintf('  LMM: %s\n', formula);
    try
        lme = fitlme(T, formula);
        a = anova(lme, 'DFMethod', 'Satterthwaite');
        disp(a);
        int_row = strcmp(string(a.Term), 'genotype:speed');
        if any(int_row)
            fprintf('  >>> Genotype × Speed interaction: p = %.4g\n', a.pValue(int_row));
        end
        geno_row = strcmp(string(a.Term), 'genotype');
        if any(geno_row)
            fprintf('  >>> Genotype main effect: p = %.4g\n', a.pValue(geno_row));
        end
    catch ME
        warning('Retina-level LMM failed for %s: %s', outcome_label, ME.message);
    end
end

function run_cell_lme(T, outcome_label, label_wt, label_ko)
    fprintf('\n  [%s]\n', outcome_label);
    if isempty(T) || height(T) < 8
        warning('Too few observations for cell-level LMM (%s).', outcome_label);
        return;
    end
    geno = string(T.genotype);
    n_wt = numel(unique(T.replicate_id(geno == string(label_wt))));
    n_ko = numel(unique(T.replicate_id(geno == string(label_ko))));
    n_cells = numel(unique(T.cell_id));
    fprintf('  n rows = %d | cells = %d | %s reps = %d | %s reps = %d\n', ...
        height(T), n_cells, label_wt, n_wt, label_ko, n_ko);
    if n_wt < 2 || n_ko < 2 || exist('fitlme', 'file') ~= 2
        warning('Skipping cell-level LMM for %s.', outcome_label);
        return;
    end
    counts = groupcounts(T, 'cell_id');
    if any(counts.GroupCount > 1)
        formula = 'value ~ genotype*speed + (1|replicate_id) + (1|cell_id)';
    else
        formula = 'value ~ genotype*speed + (1|replicate_id)';
    end
    fprintf('  LMM: %s\n', formula);
    try
        lme = fitlme(T, formula);
        a = anova(lme, 'DFMethod', 'Satterthwaite');
        disp(a);
        int_row = strcmp(string(a.Term), 'genotype:speed');
        if any(int_row)
            fprintf('  >>> Genotype × Speed interaction: p = %.4g\n', a.pValue(int_row));
        end
    catch ME
        warning('Cell-level LMM failed for %s: %s', outcome_label, ME.message);
    end
end

function run_per_speed_lme(T, speeds, outcome_label, label_wt, label_ko)
    fprintf('  Per-speed LMM (%s): value ~ genotype + (1|replicate_id)\n', outcome_label);
    if exist('fitlme', 'file') ~= 2
        return;
    end
    stats = table('Size', [0 7], ...
        'VariableTypes', {'double', 'double', 'double', 'double', 'double', 'double', 'double'}, ...
        'VariableNames', {'speed_cycs', 'n_wt', 'n_ko', 'delta_wt_minus_ko', 'p', 'beta_ko', 'se_ko'});
    for s = 1:numel(speeds)
        spd = speeds(s);
        Ts = T(T.speed == categorical(spd), :);
        if height(Ts) < 8, continue; end
        geno = string(Ts.genotype);
        n_wt = numel(unique(Ts.replicate_id(geno == string(label_wt))));
        n_ko = numel(unique(Ts.replicate_id(geno == string(label_ko))));
        mu_wt = mean(Ts.value(geno == string(label_wt)), 'omitnan');
        mu_ko = mean(Ts.value(geno == string(label_ko)), 'omitnan');
        p = NaN; beta_ko = NaN; se_ko = NaN;
        try
            Ts.genotype = categorical(Ts.genotype, {label_wt, label_ko});
            lme = fitlme(Ts, 'value ~ genotype + (1|replicate_id)');
            a = anova(lme, 'DFMethod', 'Satterthwaite');
            geno_row = find(strcmp(string(a.Term), 'genotype'), 1);
            if ~isempty(geno_row), p = a.pValue(geno_row); end
            fe = lme.Coefficients;
            ko_name = "genotype_" + string(label_ko);
            ko_row = find(fe.Name == ko_name, 1);
            if ~isempty(ko_row)
                beta_ko = fe.Estimate(ko_row);
                se_ko = fe.SE(ko_row);
            end
        catch ME
            warning('Per-speed LMM failed at %.4g (%s): %s', spd, outcome_label, ME.message);
        end
        stats = [stats; {spd, n_wt, n_ko, mu_wt - mu_ko, p, beta_ko, se_ko}]; %#ok<AGROW>
    end
    if isempty(stats) || height(stats) == 0, return; end
    q = fdr_bh(stats.p);
    for i = 1:height(stats)
        star = '';
        if q(i) < 0.05, star = ' *'; end
        fprintf(['    speed=%.4g | n_%s=%d n_%s=%d | delta=%.4g | beta_%s=%.4g +/- %.4g | ' ...
            'p=%.4g q_FDR=%.4g%s\n'], ...
            stats.speed_cycs(i), label_wt, stats.n_wt(i), label_ko, stats.n_ko(i), ...
            stats.delta_wt_minus_ko(i), label_ko, stats.beta_ko(i), stats.se_ko(i), ...
            stats.p(i), q(i), star);
    end
end

function ids = get_replicate_ids(dataset, level)
    switch lower(level)
        case 'fov'
            ids = string(dataset.FOV_id(:));
        case 'retina'
            ids = string(dataset.retina_id(:));
        otherwise
            error('level must be ''FOV'' or ''retina''');
    end
end

function angles = direction_angles(n_dir)
    switch n_dir
        case 4,  angles = deg2rad([0 90 180 270]);
        case 8,  angles = deg2rad(0:45:315);
        case 12, angles = deg2rad(0:30:330);
        otherwise
            angles = deg2rad(linspace(0, 360, n_dir + 1));
            angles = angles(1:end-1);
    end
end

function tag = speed_to_tag(speed)
    tag = strrep(num2str(speed), '.', 'p');
end

function [data_all, group_speed, group_geno, x_pos] = build_boxplot_vectors( ...
        mean_wt, speeds, label_wt, mean_ko, label_ko)

    nSpd = numel(speeds);
    has_ko = nargin >= 5 && ~isempty(mean_ko);

    data_all = [];
    group_speed = {};
    group_geno = {};
    x_pos = [];

    x = 0;
    for s = 1:nSpd
        y_wt = mean_wt(:, s);
        y_wt = y_wt(isfinite(y_wt));
        data_all = [data_all; y_wt]; %#ok<AGROW>
        group_speed = [group_speed; repmat({speed_label(speeds(s))}, numel(y_wt), 1)]; %#ok<AGROW>
        group_geno  = [group_geno;  repmat({label_wt}, numel(y_wt), 1)]; %#ok<AGROW>
        x = x + 1;
        x_pos = [x_pos; x * ones(numel(y_wt), 1)]; %#ok<AGROW>

        if has_ko
            y_ko = mean_ko(:, s);
            y_ko = y_ko(isfinite(y_ko));
            data_all = [data_all; y_ko]; %#ok<AGROW>
            group_speed = [group_speed; repmat({speed_label(speeds(s))}, numel(y_ko), 1)]; %#ok<AGROW>
            group_geno  = [group_geno;  repmat({label_ko}, numel(y_ko), 1)]; %#ok<AGROW>
            x = x + 1;
            x_pos = [x_pos; x * ones(numel(y_ko), 1)]; %#ok<AGROW>
        end
    end
end

function lbl = speed_label(speed)
    if speed == 0.5
        lbl = '0.5';
    else
        lbl = num2str(speed);
    end
end

function s = metric_label(metric)
    switch lower(metric)
        case 'dsi',  s = 'DSI';
        case 'pd',   s = 'PD';
        case 'nd',   s = 'ND';
        case 'pdnd', s = 'PD-ND';
        otherwise,   s = upper(metric);
    end
end

function style_axes()
    ax = gca;
    ax.FontSize = 16;
    ax.Box = 'off';
    ax.LineWidth = 1.5;
end

function p = ranksum_safe(x, y)
    if numel(x) >= 1 && numel(y) >= 1
        p = ranksum(x, y);
    else
        p = NaN;
    end
end

function print_ranksum_table(T, id_cols, comparison_label, n_cols)
    if isempty(T) || height(T) == 0
        return;
    end
    q = fdr_bh(T.p);
    sig = q < 0.05;
    for i = 1:height(T)
        id_str = '';
        for k = 1:numel(id_cols)
            val = T.(id_cols{k})(i);
            if isnumeric(val)
                id_str = [id_str, sprintf(' %s=%.4g', id_cols{k}, val)]; %#ok<AGROW>
            else
                id_str = [id_str, sprintf(' %s=%s', id_cols{k}, string(val))]; %#ok<AGROW>
            end
        end
        n_str = '';
        for k = 1:numel(n_cols)
            n_str = [n_str, sprintf(' %s=%d', n_cols{k}, T.(n_cols{k})(i))]; %#ok<AGROW>
        end
        star = '';
        if sig(i), star = ' *'; end
        fprintf('%s |%s |%s | p=%.4g q_FDR=%.4g%s\n', ...
            comparison_label, id_str, n_str, T.p(i), q(i), star);
    end
    fprintf('  (%d tests, BH-FDR within this family; * q < 0.05)\n', height(T));
end

function q = fdr_bh(p)
    p = p(:);
    q = nan(size(p));
    valid = isfinite(p);
    pv = p(valid);
    m = numel(pv);
    if m == 0, return; end
    [psorted, ord] = sort(pv);
    ranks = (1:m)';
    qtemp = psorted .* m ./ ranks;
    for i = m - 1:-1:1
        qtemp(i) = min(qtemp(i), qtemp(i + 1));
    end
    qtemp = min(qtemp, 1);
    qv = nan(m, 1);
    qv(ord) = qtemp;
    q(valid) = qv;
end
