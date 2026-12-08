% plot_grating_example_representative.m
% REPRESENTATIVE example cells: one WT and one KO DSGC, at all grating speeds.
% Same figures as plot_grating_example_polar.m; only the pairing differs.
%
% Cohort = same fixed cohort as compare_grating_one_speed_selected.m
% (DSp < DSp_thr & DSI > DSI_thr at sel_speed, complete at all speeds).
%
% Pairing (instead of "similar DSI at the slowest speed"):
%   1) Representativeness of each cell = RMS over speeds of
%        (DSI_cell(s) - median DSI of its genotype(s)) / pooled IQR(s)
%      -> small = the cell follows its genotype's DSI-vs-speed profile.
%   2) Amplitude filter: PD response at sel_speed (dF/F at the PD bin) must
%      lie within the pooled [amp_prct] percentiles, so neither cell is a
%      weak / saturated outlier.
%   3) Pair score = z_wt + z_ko + w_amp * |log amp_wt - log amp_ko| / IQR(log amp)
%      -> both cells typical for their genotype AND with similar PD
%      amplitude at sel_speed. Amplitude is matched only at sel_speed on
%      purpose: the KO PD drop at fast speeds is the effect we want to show.
%   Greedy: best pairs first, each cell (optionally each FOV) used once.
%
% Thin lines  = single repetitions (max over time per trial x direction).
% Thick line  = mean_grating_resp_* from the grouped file, i.e. the tuning
%               the DSI was computed from (max of the trial-averaged trace).
%               NOTE: this is not exactly the mean of the thin per-rep maxima;
%               it is kept so the plotted tuning matches the reported DSI.
%
% Single repetitions are not stored in the grouped .mat, so they are
% reloaded from the source ds_*.mat for the two selected cells only.
%
% Per example pair, three figures:
%   1) polar plots (above)
%   2) PD / ND calcium traces at every speed (rows WT, KO): thin = single
%      trials, thick = trial mean; grey band = grating moving. PD/ND are
%      the directions closest to theta at sel_speed (locked, as in
%      compare_grating_one_speed_selected.m), ND = PD + 180°.
%   3) linear PD-aligned tuning (direction relative to PD, −180..180°),
%      one panel per genotype, speeds as colour gradient (light = slow).
%      Line = stored tuning (same as polar thick line / DSI); band = ± SEM
%      over trials of the per-trial maxima.
%   4) same PD / ND traces as (2), with the first cut_sec (= 2 s, stationary
%      grating) removed; y axis drawn only on the leftmost column.
%
% Prerequisite: group_data_grating_dff.m

clear;

%% --- settings (keep in sync with compare_grating_one_speed_selected.m) ---
path_wt = '<DATA_ROOT>/gratings_speed_analysis/wt_grating_data_max_prefnull_dff.mat';
path_ko = '<DATA_ROOT>/gratings_speed_analysis/ko_grating_data_max_prefnull_dff.mat';
data_root = '<DATA_ROOT>/gratings_speed_analysis';

label_wt = 'WT';
label_ko = 'KO';
col_wt = [0 0 0];
col_ko = [144 0 0] / 255;

sel_speed = 1;      % cyc/s — cohort defined here
DSp_thr   = 0.01;
DSI_thr   = 0.3;

n_examples = 15;    % number of WT/KO example pairs (each cell used at most once)
n_cand     = 200;    % per genotype: keep the n_cand most representative cells
amp_prct   = [25 75];   % pooled percentile window for PD amplitude @ sel_speed
w_amp      = 1;     % weight of amplitude mismatch in the pair score
one_per_fov = true; % do not reuse a FOV across example pairs (more diverse examples)

spatial_period_um = 125;   % µm per grating cycle (for µm/s labels)

% Set both to equal-length vectors of row indices to override automatic pairs.
manual_idx_wt = [];
manual_idx_ko = [];

save_dir = '<OUTPUT_DIR>/example_representative';      % '' = no export; else vector PDFs per panel
show_figs = false;  % false = figures are created invisibly, saved to save_dir, then closed
assert(show_figs || ~isempty(save_dir), 'show_figs = false requires a save_dir');
fig_vis = 'on';  if ~show_figs, fig_vis = 'off'; end

%% --- load ---
S_wt = load(path_wt);
S_ko = load(path_ko);
D_wt = S_wt.dataset;  P_wt = S_wt.params;
D_ko = S_ko.dataset;  P_ko = S_ko.params;
grating_speeds = P_wt.grating_speeds;
% NOTE: params.DSp_thr (grouping default 0.05) is intentionally NOT used here.
assert(any(grating_speeds == sel_speed), 'sel_speed must be in grating_speeds');

%% --- cohort (complete data at all speeds) ---
mask_wt = ds_mask_at_speed(D_wt, sel_speed, DSp_thr, DSI_thr) & complete_mask(D_wt, grating_speeds);
mask_ko = ds_mask_at_speed(D_ko, sel_speed, DSp_thr, DSI_thr) & complete_mask(D_ko, grating_speeds);
fprintf('\nCohort (DS @ %.3g cyc/s, complete at all speeds): %s n=%d | %s n=%d\n', ...
    sel_speed, label_wt, sum(mask_wt), label_ko, sum(mask_ko));

%% --- representativeness: DSI profile close to genotype median at every speed ---
idx_wt = find(mask_wt);
idx_ko = find(mask_ko);
M_wt = dsi_matrix(D_wt, grating_speeds);          % all rows x speeds
M_ko = dsi_matrix(D_ko, grating_speeds);
med_wt = median(M_wt(idx_wt, :), 1);
med_ko = median(M_ko(idx_ko, :), 1);
q_dsi = prctile([M_wt(idx_wt, :); M_ko(idx_ko, :)], [25 75], 1);
iqr_dsi = max(q_dsi(2, :) - q_dsi(1, :), eps);    % pooled spread per speed
z_wt = sqrt(mean(((M_wt - med_wt) ./ iqr_dsi) .^ 2, 2));
z_ko = sqrt(mean(((M_ko - med_ko) ./ iqr_dsi) .^ 2, 2));

fprintf('\nMedian DSI per speed (%s cyc/s):\n', mat2str(grating_speeds));
fprintf('   %s: %s\n   %s: %s\n', label_wt, mat2str(med_wt, 2), label_ko, mat2str(med_ko, 2));

%% --- PD amplitude at sel_speed ---
tag_sel = speed_to_tag(sel_speed);
amp_wt = pd_amplitude(D_wt, tag_sel);
amp_ko = pd_amplitude(D_ko, tag_sel);
q_amp = prctile([amp_wt(idx_wt); amp_ko(idx_ko)], amp_prct);
q_log = prctile(log([amp_wt(idx_wt); amp_ko(idx_ko)]), [25 75]);
iqr_log_amp = max(diff(q_log), eps);
fprintf('PD dF/F @ %g cyc/s: pooled P%g=%.2f  P%g=%.2f | median %s %.2f  %s %.2f\n', ...
    sel_speed, amp_prct(1), q_amp(1), amp_prct(2), q_amp(2), ...
    label_wt, median(amp_wt(idx_wt)), label_ko, median(amp_ko(idx_ko)));

%% --- candidates and pair score ---
cand_wt = idx_wt(amp_wt(idx_wt) >= q_amp(1) & amp_wt(idx_wt) <= q_amp(2));
cand_ko = idx_ko(amp_ko(idx_ko) >= q_amp(1) & amp_ko(idx_ko) <= q_amp(2));
[~, o] = sort(z_wt(cand_wt));  cand_wt = cand_wt(o(1:min(n_cand, end)));
[~, o] = sort(z_ko(cand_ko));  cand_ko = cand_ko(o(1:min(n_cand, end)));
fprintf('Candidates (amplitude in window, top %d by representativeness): %s %d | %s %d\n', ...
    n_cand, label_wt, numel(cand_wt), label_ko, numel(cand_ko));

[IW, IK] = ndgrid(cand_wt, cand_ko);
IW = IW(:);  IK = IK(:);
d_amp = abs(log(amp_wt(IW)) - log(amp_ko(IK))) / iqr_log_amp;
score = z_wt(IW) + z_ko(IK) + w_amp * d_amp;
[score, ord] = sort(score);
IW = IW(ord);  IK = IK(ord);

if ~isempty(manual_idx_wt) && ~isempty(manual_idx_ko)
    assert(numel(manual_idx_wt) == numel(manual_idx_ko), 'manual_idx_wt/ko must have equal length');
    pick_wt = manual_idx_wt(:);  pick_ko = manual_idx_ko(:);
    if ~all(mask_wt(pick_wt)) || ~all(mask_ko(pick_ko))
        warning('Some manual cells are not in the DS cohort.');
    end
    pick_s = z_wt(pick_wt) + z_ko(pick_ko) + ...
        w_amp * abs(log(amp_wt(pick_wt)) - log(amp_ko(pick_ko))) / iqr_log_amp;
else
    % greedy: best pairs first; each cell (and optionally each FOV) used once
    pick_wt = [];  pick_ko = [];  pick_s = [];
    used_fov_wt = strings(0);  used_fov_ko = strings(0);
    for k = 1:numel(IW)
        if any(pick_wt == IW(k)) || any(pick_ko == IK(k)), continue; end
        fw = string(D_wt.FOV_id{IW(k)});  fk = string(D_ko.FOV_id{IK(k)});
        if one_per_fov && (any(used_fov_wt == fw) || any(used_fov_ko == fk)), continue; end
        pick_wt(end + 1, 1) = IW(k); %#ok<AGROW>
        pick_ko(end + 1, 1) = IK(k); %#ok<AGROW>
        pick_s(end + 1, 1) = score(k); %#ok<AGROW>
        used_fov_wt(end + 1) = fw; %#ok<AGROW>
        used_fov_ko(end + 1) = fk; %#ok<AGROW>
        if numel(pick_wt) >= n_examples, break; end
    end
end
n_pairs = numel(pick_wt);

fprintf('\n%d example pairs (lower score = more representative):\n', n_pairs);
fprintf('     (columns after retina: DSI at %s cyc/s | z | PD amp @ %g cyc/s)\n', ...
    mat2str(grating_speeds), sel_speed);
fprintf('     median %s:%s\n', label_wt, sprintf(' %.2f', med_wt));
fprintf('     median %s:%s\n', label_ko, sprintf(' %.2f', med_ko));
for k = 1:n_pairs
    fprintf('#%2d  score=%.2f\n', k, pick_s(k));
    print_cell_row(D_wt, pick_wt(k), label_wt, grating_speeds);
    fprintf('   | z=%.2f | amp=%.2f\n', z_wt(pick_wt(k)), amp_wt(pick_wt(k)));
    print_cell_row(D_ko, pick_ko(k), label_ko, grating_speeds);
    fprintf('   | z=%.2f | amp=%.2f\n', z_ko(pick_ko(k)), amp_ko(pick_ko(k)));
end

src_cache = containers.Map('KeyType', 'char', 'ValueType', 'any');   % FOV -> ds

for kp = 1:n_pairs
i_wt = pick_wt(kp);
i_ko = pick_ko(kp);

%% --- reload single repetitions ---
fprintf('\n[Pair %d/%d] loading single repetitions...\n', kp, n_pairs);
[reps_wt, tr_wt, on_wt, off_wt] = load_cell_reps(D_wt, P_wt, i_wt, grating_speeds, fullfile(data_root, 'wt'), src_cache);
[reps_ko, tr_ko, on_ko, off_ko] = load_cell_reps(D_ko, P_ko, i_ko, grating_speeds, fullfile(data_root, 'ko'), src_cache);

%% --- summary ---
print_cell_summary(D_wt, i_wt, label_wt, grating_speeds, reps_wt);
print_cell_summary(D_ko, i_ko, label_ko, grating_speeds, reps_ko);

%% --- shared radial limit (within pair) ---
r_max = 0;
for s = 1:numel(grating_speeds)
    tag = speed_to_tag(grating_speeds(s));
    r_max = max([r_max, reps_wt{s}(:)', D_wt.(['mean_grating_resp_' tag]){i_wt}(:)', ...
                        reps_ko{s}(:)', D_ko.(['mean_grating_resp_' tag]){i_ko}(:)']);
end
[r_lim, r_ticks] = nice_rlim(r_max);

%% --- plot ---
nS = numel(grating_speeds);
fig = figure('Name', sprintf('Example %d — WT row %d vs KO row %d', kp, i_wt, i_ko), 'Color', 'w', ...
    'Position', [100 100 300 * nS 650], 'Visible', fig_vis);
tl = tiledlayout(fig, 2, nS, 'TileSpacing', 'compact', 'Padding', 'compact');

rows = {struct('D', D_wt, 'i', i_wt, 'reps', {reps_wt}, 'col', col_wt, 'lbl', label_wt), ...
        struct('D', D_ko, 'i', i_ko, 'reps', {reps_ko}, 'col', col_ko, 'lbl', label_ko)};
axs = gobjects(2, nS);
for g = 1:2
    R = rows{g};
    for s = 1:nS
        tag = speed_to_tag(grating_speeds(s));
        mean_resp = R.D.(['mean_grating_resp_' tag]){R.i}(:)';
        dsi = R.D.(['DSI_grating_' tag])(R.i);
        ang = direction_angles(numel(mean_resp));
        ang_c = [ang ang(1)];

        ax = polaraxes(tl);
        ax.Layout.Tile = (g - 1) * nS + s;
        hold(ax, 'on');
        reps = R.reps{s};   % trials x directions
        for t = 1:size(reps, 1)
            polarplot(ax, ang_c, [reps(t, :) reps(t, 1)], '-', ...
                'Color', [R.col 0.3], 'LineWidth', 1);
        end
        polarplot(ax, ang_c, [mean_resp mean_resp(1)], '-', ...
            'Color', R.col, 'LineWidth', 3);
        hold(ax, 'off');

        rlim(ax, [0 r_lim]);
        ax.RTick = r_ticks;
        ax.RAxisLocation = 45;
        ax.ThetaTick = [];
        ax.GridColor = R.col;
        ax.GridAlpha = 0.6;
        ax.LineWidth = 1.5;
        ax.FontSize = 14;
        title(ax, sprintf('%s cyc/s | DSI %.2f', speed_label(grating_speeds(s)), dsi), ...
            'FontWeight', 'normal');
        axs(g, s) = ax;
    end
end
title(tl, sprintf(['Example %d  |  Mean dF/F  |  %s %s (row %d)  vs  %s %s (row %d)\n' ...
    'DS @ %.3g cyc/s, representative pair (DSI near genotype median at all speeds, ' ...
    'similar PD amplitude @ %.3g cyc/s)'], kp, ...
    label_wt, string(D_wt.FOV_id{i_wt}), i_wt, label_ko, string(D_ko.FOV_id{i_ko}), i_ko, ...
    sel_speed, sel_speed), 'FontSize', 14, 'Interpreter', 'none');

%% --- optional export: one vector PDF per panel ---
if ~isempty(save_dir)
    if startsWith(save_dir, '~')   % exportgraphics does not expand '~'
        save_dir = fullfile(getenv('HOME'), extractAfter(save_dir, 1));
    end
    if ~isfolder(save_dir), mkdir(save_dir); end
    pair_tag = sprintf('ex%02d_wt%d_ko%d', kp, i_wt, i_ko);
    for g = 1:2
        for s = 1:nS
            fn = fullfile(save_dir, sprintf('%s_%s_%scycs.pdf', ...
                pair_tag, rows{g}.lbl, speed_to_tag(grating_speeds(s))));
            exportgraphics(axs(g, s), fn, 'ContentType', 'vector');
        end
    end
    exportgraphics(fig, fullfile(save_dir, [pair_tag '_all.pdf']), 'ContentType', 'vector');
    fprintf('Saved panels to %s\n', save_dir);
end

%% --- Fig 2: PD / ND calcium traces at every speed ---
fs_tr = 10;
if isfield(P_wt, 'fs'), fs_tr = P_wt.fs; end
tag_sel = speed_to_tag(sel_speed);
cells_tr = {struct('D', D_wt, 'i', i_wt, 'tr', {tr_wt}, 'reps', {reps_wt}, 'on', on_wt, 'off', off_wt, ...
                   'col', col_wt, 'lbl', label_wt), ...
            struct('D', D_ko, 'i', i_ko, 'tr', {tr_ko}, 'reps', {reps_ko}, 'on', on_ko, 'off', off_ko, ...
                   'col', col_ko, 'lbl', label_ko)};

% PD / ND direction index per cell (locked to sel_speed)
for g = 1:2
    nDir = size(cells_tr{g}.tr{1}, 2);
    ang = direction_angles(nDir);
    th = cells_tr{g}.D.(['theta_grating_' tag_sel])(cells_tr{g}.i);
    [~, k_pd] = min(abs(angle(exp(1i * (ang - th)))));
    cells_tr{g}.k_pd = k_pd;
    cells_tr{g}.k_nd = mod(k_pd - 1 + nDir / 2, nDir) + 1;
end

% shared y-limits over both cells, PD + ND, all speeds
y_all = [];
for g = 1:2
    for s = 1:nS
        tr = cells_tr{g}.tr{s};
        y_all = [y_all; reshape(tr(:, [cells_tr{g}.k_pd cells_tr{g}.k_nd], :), [], 1)]; %#ok<AGROW>
    end
end
y_lim_tr = [min(y_all), max(y_all)] + [-0.05 0.05] * range(y_all);

fig2 = figure('Name', sprintf('Example %d — PD/ND traces', kp), 'Color', 'w', ...
    'Position', [120 120 260 * nS 520], 'Visible', fig_vis);
tl2 = tiledlayout(fig2, 2, nS, 'TileSpacing', 'compact', 'Padding', 'compact');
for g = 1:2
    C = cells_tr{g};
    col_nd = 0.45 * C.col + 0.55;          % lighter shade for ND
    for s = 1:nS
        tr = C.tr{s};
        nT = size(tr, 1);  T = size(tr, 3);
        t = (0:T - 1) / fs_tr;
        pd_tr = reshape(tr(:, C.k_pd, :), nT, T);
        nd_tr = reshape(tr(:, C.k_nd, :), nT, T);

        ax = nexttile(tl2, (g - 1) * nS + s);
        hold(ax, 'on');
        patch(ax, [C.on(s) C.off(s) C.off(s) C.on(s)], y_lim_tr([1 1 2 2]), [0.92 0.92 0.92], ...
            'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax, t, nd_tr', '-', 'Color', [col_nd 0.5], 'LineWidth', 0.5, 'HandleVisibility', 'off');
        plot(ax, t, pd_tr', '-', 'Color', [C.col 0.3], 'LineWidth', 0.5, 'HandleVisibility', 'off');
        h_nd = plot(ax, t, mean(nd_tr, 1), '-', 'Color', col_nd, 'LineWidth', 2.5);
        h_pd = plot(ax, t, mean(pd_tr, 1), '-', 'Color', C.col, 'LineWidth', 2.5);
        hold(ax, 'off');
        ylim(ax, y_lim_tr);  xlim(ax, [0 t(end)]);
        title(ax, sprintf('%s | %g \\mum/s | DSI %.2f', C.lbl, grating_speeds(s) * spatial_period_um, ...
            C.D.(['DSI_grating_' speed_to_tag(grating_speeds(s))])(C.i)), 'FontWeight', 'normal');
        if s == 1, ylabel(ax, 'dF/F'); else, ax.YTickLabel = []; end
        if g == 2, xlabel(ax, 'Time (s)'); end
        if s == 1, legend(ax, [h_pd h_nd], {'PD', 'ND'}, 'Location', 'northwest', 'Box', 'off'); end
        box(ax, 'off');  ax.TickDir = 'out';  ax.FontSize = 11;
    end
end
title(tl2, sprintf(['Example %d  |  PD/ND traces (PD from %g \\mum/s)  |  thin = trials, thick = mean, ' ...
    'grey = grating moving'], kp, sel_speed * spatial_period_um), 'FontSize', 12);

%% --- Fig 3: linear PD-aligned tuning, speeds as colour gradient ---
fig3 = figure('Name', sprintf('Example %d — linear tuning', kp), 'Color', 'w', ...
    'Position', [140 140 720 340], 'Visible', fig_vis);
tl3 = tiledlayout(fig3, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax3 = gobjects(1, 2);
for g = 1:2
    C = cells_tr{g};
    nDir = size(C.reps{1}, 2);
    step = 360 / nDir;
    xdeg = -180:step:180;                              % PD at 0, ND at ±180
    xidx = mod(round(xdeg / step), nDir) + 1;          % index into PD-aligned vector
    w = linspace(0.3, 1, nS);                          % light (slow) -> full colour (fast)
    ax = nexttile(tl3);  hold(ax, 'on');
    h = gobjects(1, nS);
    for s = 1:nS
        cs = (1 - w(s)) * [0.85 0.85 0.85] + w(s) * C.col;
        mu = circshift(C.D.(['mean_grating_resp_' speed_to_tag(grating_speeds(s))]){C.i}(:)', -(C.k_pd - 1));
        rp = circshift(C.reps{s}, -(C.k_pd - 1), 2);
        se = std(rp, 0, 1) / sqrt(size(rp, 1));
        mu = mu(xidx);  se = se(xidx);
        fill(ax, [xdeg fliplr(xdeg)], [mu - se fliplr(mu + se)], cs, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.2, 'HandleVisibility', 'off');
        h(s) = plot(ax, xdeg, mu, '-o', 'Color', cs, 'MarkerFaceColor', cs, ...
            'MarkerSize', 4, 'LineWidth', 2);
    end
    hold(ax, 'off');
    xlim(ax, [-180 180]);
    set(ax, 'XTick', -180:90:180, 'XTickLabel', {'ND', '-90', 'PD', '90', 'ND'}, ...
        'TickDir', 'out', 'FontSize', 11, 'Box', 'off');
    xlabel(ax, 'Direction relative to PD (°)');
    if g == 1, ylabel(ax, 'dF/F (max of trial mean)'); end
    title(ax, sprintf('%s (row %d)', C.lbl, C.i), 'FontWeight', 'normal');
    legend(ax, h, compose('%g \\mum/s', grating_speeds * spatial_period_um), ...
        'Location', 'northeast', 'Box', 'off');
    ax3(g) = ax;
end
linkaxes(ax3, 'y');
title(tl3, sprintf('Example %d  |  PD-aligned tuning (PD from %g \\mum/s), band = \\pm SEM over trials', ...
    kp, sel_speed * spatial_period_um), 'FontSize', 12);

%% --- Fig 4: PD / ND traces, stationary grating removed, y axis only on left column ---
cut_sec = 2;     % drop the first cut_sec s of each trial (non-moving grating)
n_cut = round(cut_sec * fs_tr);

% shared y-limits computed on the kept (moving) part only
y_all = [];
for g = 1:2
    for s = 1:nS
        tr = cells_tr{g}.tr{s};
        tr = tr(:, [cells_tr{g}.k_pd cells_tr{g}.k_nd], n_cut + 1:end);
        y_all = [y_all; tr(:)]; %#ok<AGROW>
    end
end
y_lim_mv = [min(y_all), max(y_all)] + [-0.05 0.05] * range(y_all);

fig4 = figure('Name', sprintf('Example %d — PD/ND traces (moving only)', kp), 'Color', 'w', ...
    'Position', [160 160 260 * nS 520], 'Visible', fig_vis);
tl4 = tiledlayout(fig4, 2, nS, 'TileSpacing', 'compact', 'Padding', 'compact');
for g = 1:2
    C = cells_tr{g};
    col_nd = 0.45 * C.col + 0.55;
    for s = 1:nS
        tr = C.tr{s}(:, :, n_cut + 1:end);
        nT = size(tr, 1);  T = size(tr, 3);
        t = (0:T - 1) / fs_tr;               % 0 = cut_sec after trial start
        pd_tr = reshape(tr(:, C.k_pd, :), nT, T);
        nd_tr = reshape(tr(:, C.k_nd, :), nT, T);

        ax = nexttile(tl4, (g - 1) * nS + s);
        hold(ax, 'on');
        m_on = max(C.on(s) - cut_sec, 0);  m_off = C.off(s) - cut_sec;   % motion window, shifted
        patch(ax, [m_on m_off m_off m_on], y_lim_mv([1 1 2 2]), [0.92 0.92 0.92], ...
            'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax, t, nd_tr', '-', 'Color', [col_nd 0.5], 'LineWidth', 0.5, 'HandleVisibility', 'off');
        plot(ax, t, pd_tr', '-', 'Color', [C.col 0.3], 'LineWidth', 0.5, 'HandleVisibility', 'off');
        h_nd = plot(ax, t, mean(nd_tr, 1), '-', 'Color', col_nd, 'LineWidth', 2.5);
        h_pd = plot(ax, t, mean(pd_tr, 1), '-', 'Color', C.col, 'LineWidth', 2.5);
        hold(ax, 'off');
        ylim(ax, y_lim_mv);  xlim(ax, [0 t(end)]);
        title(ax, sprintf('%s | %g \\mum/s | DSI %.2f', C.lbl, grating_speeds(s) * spatial_period_um, ...
            C.D.(['DSI_grating_' speed_to_tag(grating_speeds(s))])(C.i)), 'FontWeight', 'normal');
        box(ax, 'off');  ax.TickDir = 'out';  ax.FontSize = 11;
        if s == 1
            ylabel(ax, 'dF/F');
            legend(ax, [h_pd h_nd], {'PD', 'ND'}, 'Location', 'northwest', 'Box', 'off');
        else
            ax.YAxis.Visible = 'off';        % no y axis line / ticks / labels
        end
        if g == 2, xlabel(ax, 'Time (s)'); end
    end
end
title(tl4, sprintf(['Example %d  |  PD/ND traces, grating moving only (first %g s cut)  |  ' ...
    'PD from %g \\mum/s  |  thin = trials, thick = mean, grey = grating moving'], kp, cut_sec, sel_speed * spatial_period_um), ...
    'FontSize', 12);

if ~isempty(save_dir)
    exportgraphics(fig2, fullfile(save_dir, [pair_tag '_traces.pdf']), 'ContentType', 'vector');
    exportgraphics(fig3, fullfile(save_dir, [pair_tag '_linear_tuning.pdf']), 'ContentType', 'vector');
    exportgraphics(fig4, fullfile(save_dir, [pair_tag '_traces_moving.pdf']), 'ContentType', 'vector');
end
if ~show_figs, close([fig fig2 fig3 fig4]); end   % free memory: 4 figures x n_examples pairs

end   % pair loop

%% ===================== local functions =====================

function mask = ds_mask_at_speed(dataset, speed, dsp_thr, dsi_thr)
    tag = speed_to_tag(speed);
    dsi = dataset.(['DSI_grating_' tag])(:);
    dsp = dataset.(['DSp_grating_' tag])(:);
    mask = dsp < dsp_thr & dsi > dsi_thr & isfinite(dsi) & isfinite(dsp);
end

function mask = complete_mask(dataset, speeds)
    n = numel(dataset.FOV_id);
    mask = true(n, 1);
    for s = 1:numel(speeds)
        tag = speed_to_tag(speeds(s));
        dsi = dataset.(['DSI_grating_' tag])(:);
        resp = dataset.(['mean_grating_resp_' tag])(:);
        mask = mask & isfinite(dsi) & ~cellfun(@isempty, resp);
    end
end

function [reps, traces, t_on, t_off] = load_cell_reps(D, P, row, speeds, fallback_folder, cache)
% Returns reps{s} = trials x directions (max over time per trial/direction).
% traces{s} = trials x directions x time, FULL trial dF/F (incl. the
% stationary pause); t_on(s) / t_off(s) = start / end of grating motion (s).
% cache: containers.Map (handle) FOV id -> ds struct, to avoid reloading files.
    fov = string(D.FOV_id{row});
    all_fov = string(D.FOV_id(:));
    local_idx = sum(all_fov(1:row) == fov);   % position of cell within its FOV

    if isfield(P, 'source_folder') && isfolder(P.source_folder)
        folder = P.source_folder;
    else
        folder = fallback_folder;
    end
    if isfield(P, 'source_files')
        files = string(P.source_files);
    else
        f = dir(fullfile(folder, 'ds_*.mat'));
        files = string({f.name});
    end
    extra_drop_sec = 0;
    if isfield(P, 'extra_drop_sec'), extra_drop_sec = P.extra_drop_sec; end
    fs = 10;
    if isfield(P, 'fs'), fs = P.fs; end

    % try files whose name contains the FOV id first
    hit = contains(files, fov);
    files = [files(hit) files(~hit)];

    ds = [];
    key = char(fov);
    if isKey(cache, key)
        ds = cache(key);
        fprintf('  %s row %d -> cached (cell %d in FOV)\n', fov, row, local_idx);
    end
    for k = 1:numel(files)
        if ~isempty(ds), break; end
        S = load(fullfile(folder, files(k)), 'ds');
        if isfield(S, 'ds') && string(S.ds.dataset_id) == fov
            ds = S.ds;
            fprintf('  %s row %d -> %s (cell %d in FOV)\n', fov, row, files(k), local_idx);
            break;
        end
    end
    if isempty(ds)
        error('Source file for FOV %s not found in %s', fov, folder);
    end
    cache(key) = ds; %#ok<NASGU>  (handle object: persists for caller)

    reps = cell(1, numel(speeds));
    traces = cell(1, numel(speeds));
    t_on = zeros(1, numel(speeds));
    t_off = nan(1, numel(speeds));
    for ii = 1:numel(ds.responses)
        r = ds.responses(ii);
        if ~strcmpi(r.type, 'grating'), continue; end
        spd = get_grating_speed(r);
        s = find(abs(speeds - spd) < 1e-6, 1);
        if isempty(s), continue; end

        dff_move = trim_stationary_grating_dff(r, fs, extra_drop_sec);
        x = dff_move(local_idx, :, :, :);              % 1 x trial x dir x time
        reps{s} = reshape(max(x, [], 4), size(x, 2), size(x, 3));

        xf = r.dff(local_idx, :, :, :);                % full trial incl. pause
        traces{s} = reshape(xf, size(xf, 2), size(xf, 3), size(xf, 4));
        opts = r.stim_data.options;
        if isfield(opts, 'specParams') && isfield(opts.specParams, 'initialPause')
            t_on(s) = opts.specParams.initialPause;
        end
        if isfield(opts, 'stimulus_trial_t')
            t_off(s) = opts.stimulus_trial_t;
        else
            t_off(s) = size(xf, 4) / fs;
        end

        % sanity check: must reproduce the stored tuning (max of trial mean)
        tm = reshape(max(mean(x, 2), [], 4), 1, []);
        stored = D.(['mean_grating_resp_' speed_to_tag(speeds(s))]){row}(:)';
        if numel(tm) ~= numel(stored) || max(abs(tm - stored)) > 1e-6 * max(1, max(abs(stored)))
            error(['Reloaded responses for %s row %d at %.3g cyc/s do not match ' ...
                'the grouped file (wrong cell index or trim window).'], fov, row, speeds(s));
        end
    end
    missing_s = cellfun(@isempty, reps);
    if any(missing_s)
        error('Speeds missing in source for %s: %s', fov, mat2str(speeds(missing_s)));
    end
end

function print_cell_row(D, i, lbl, speeds)
    fprintf('     %s row %5d | %-24s | %-14s |', lbl, i, string(D.FOV_id{i}), string(D.retina_id{i}));
    for s = 1:numel(speeds)
        fprintf(' %.2f', D.(['DSI_grating_' speed_to_tag(speeds(s))])(i));
    end
    % (no newline: caller appends z / amplitude)
end

function M = dsi_matrix(D, speeds)
% rows x speeds DSI matrix
    M = nan(numel(D.FOV_id), numel(speeds));
    for s = 1:numel(speeds)
        M(:, s) = D.(['DSI_grating_' speed_to_tag(speeds(s))])(:);
    end
end

function amp = pd_amplitude(D, tag)
% dF/F of the stored tuning (max of trial mean) at the PD bin (nearest theta)
    resp = D.(['mean_grating_resp_' tag])(:);
    th = D.(['theta_grating_' tag])(:);
    amp = nan(numel(resp), 1);
    for i = 1:numel(resp)
        r = resp{i}(:)';
        if isempty(r) || ~isfinite(th(i)), continue; end
        ang = direction_angles(numel(r));
        [~, k] = min(abs(angle(exp(1i * (ang - th(i))))));
        amp(i) = r(k);
    end
    amp(~(amp > 0)) = NaN;   % log-safe
end

function print_cell_summary(D, i, lbl, speeds, reps)
    fprintf('%s row %d | FOV %s | retina %s | %d reps\n', lbl, i, ...
        string(D.FOV_id{i}), string(D.retina_id{i}), size(reps{1}, 1));
    for s = 1:numel(speeds)
        tag = speed_to_tag(speeds(s));
        fprintf('   %4g cyc/s: DSI=%.3f  DSp=%.3g  theta=%.0f deg\n', speeds(s), ...
            D.(['DSI_grating_' tag])(i), D.(['DSp_grating_' tag])(i), ...
            rad2deg(mod(D.(['theta_grating_' tag])(i), 2 * pi)));
    end
end

function [r_lim, ticks] = nice_rlim(r_max)
    if r_max <= 0 || ~isfinite(r_max), r_max = 1; end
    steps = [0.1 0.2 0.25 0.5 1 2 2.5 5 10];
    step = steps(find(r_max ./ steps <= 4, 1));
    if isempty(step), step = 10 ^ ceil(log10(r_max / 4)); end
    r_lim = ceil(r_max / step) * step;
    ticks = step:step:r_lim;
end

function spd = get_grating_speed(response)
    sp = response.stim_data.options.specParams;
    if isfield(sp, 'cyclesPerSecond') && ~isempty(sp.cyclesPerSecond)
        spd = sp.cyclesPerSecond;
    elseif isfield(sp, 'speed') && ~isempty(sp.speed)
        spd = sp.speed;
    else
        spd = NaN;
    end
end

function dff_move = trim_stationary_grating_dff(response, fs, extra_drop_sec)
% Copied from group_data_grating_dff.m — keep identical.
    if nargin < 3 || isempty(extra_drop_sec), extra_drop_sec = 0; end
    dff = response.dff;
    opts = response.stim_data.options;
    if ~isfield(opts, 'specParams') || ~isfield(opts.specParams, 'initialPause')
        dff_move = dff;
        return;
    end
    pause_sec = opts.specParams.initialPause;
    n_pause = round(pause_sec * fs);
    n_extra = round(extra_drop_sec * fs);
    if isfield(opts, 'stimulus_trial_t')
        n_move = round((opts.stimulus_trial_t - pause_sec) * fs);
    else
        n_move = size(dff, 4) - n_pause;
    end
    i_start = n_pause + n_extra + 1;
    i_end = min(n_pause + n_move, size(dff, 4));
    dff_move = dff(:, :, :, i_start:i_end);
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

function lbl = speed_label(speed)
    lbl = num2str(speed);
end
