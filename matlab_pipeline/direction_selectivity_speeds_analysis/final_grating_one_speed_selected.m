% final_grating_one_speed_selected.m
% FINAL figure + statistics: DSI vs grating speed, WT vs KO.
%
% Data   : original grouped files (group_data_grating_dff.m):
%          DSI = (R_pref - R_null) / (R_pref + R_null), R = peak of the
%          trial-mean dF/F during motion (Tiriac et al. 2022; same index as
%          the bar analysis).
% Cohort : DS at sel_speed (DSp < DSp_thr & DSI > DSI_thr), the same cells
%          followed at every speed (as compare_grating_one_speed_selected.m).
% Replicate = retina (cells averaged within retina, retinas weighted equally).
%
% Figure (one figure, two panels; also exported separately):
%   left  : mean DSI per retina vs speed (thin lines = single retinas,
%           thick = mean ± SEM over retinas); stars = per-speed permutation q.
%   right : ΔDSI (WT − KO) per speed: hierarchical bootstrap distribution
%           (half violin), 95 % CI (line), observed difference (dot);
%           stars = per-speed permutation q.
%
% Statistics (printed and saved to stats.txt):
%   1. main test   : retina-level LMM  DSI ~ genotype*speed + (1|retina),
%                    REML, effects (sum-to-zero) coding, Satterthwaite DF
%   2. per speed   : hierarchical bootstrap (retina > cell) ΔDSI, 95 % CI, p
%                    (effect size + uncertainty for the right panel)
%   2b. per speed  : exact permutation test on retina means (all splits of
%                    retinas into WT/KO), BH-FDR -> used for the stars
%   3. per speed   : cell-level LMM DSI ~ genotype + (1|retina), BH-FDR
%   4. per speed   : ranksum on retina means, BH-FDR; Cohen's d on retina means
%
% Stars: * q < 0.05, ** q < 0.01, *** q < 0.001 (BH-corrected permutation p),
%        n.s. otherwise.
%
% Prerequisite: group_data_grating_dff.m

clear;

%% --- settings ---
path_wt = '<DATA_ROOT>/gratings_speed_analysis/wt_grating_data_max_prefnull_dff.mat';
path_ko = '<DATA_ROOT>/gratings_speed_analysis/ko_grating_data_max_prefnull_dff.mat';

label_wt = 'WT';
label_ko = 'KO';
col_wt = [0 0 0];
col_ko = [144 0 0] / 255;

sel_speed = 1;      % cyc/s (Hz) — cohort defined here
DSp_thr   = 0.05;
DSI_thr   = 0.3;

n_boot = 10000;     % hierarchical bootstrap resamples
rng_seed = 1;       % reproducible bootstrap

spatial_period_um = 250;   % µm per grating cycle (check projector calibration)

save_dir  = '<OUTPUT_DIR>/final_grating_one_speed_selected';
show_figs = false;  % false = figures created invisibly, saved, then closed

if startsWith(save_dir, '~')
    save_dir = fullfile(getenv('HOME'), extractAfter(save_dir, 1));
end
if ~isfolder(save_dir), mkdir(save_dir); end
fig_vis = 'on';  if ~show_figs, fig_vis = 'off'; end

stats_file = fullfile(save_dir, 'stats.txt');
if isfile(stats_file), delete(stats_file); end
diary(stats_file);
cleanup = onCleanup(@() diary('off'));

%% --- load + cohort ---
S_wt = load(path_wt);  S_ko = load(path_ko);
D_wt = S_wt.dataset;   D_ko = S_ko.dataset;
speeds = S_wt.params.grating_speeds(:)';
nS = numel(speeds);
speed_um = speeds * spatial_period_um;
assert(any(speeds == sel_speed), 'sel_speed must be in grating_speeds');

mask_wt = ds_mask_at_speed(D_wt, sel_speed, DSp_thr, DSI_thr);
mask_ko = ds_mask_at_speed(D_ko, sel_speed, DSp_thr, DSI_thr);

[Y_wt, rid_wt] = cohort_dsi_matrix(D_wt, speeds, mask_wt);   % cells x speeds
[Y_ko, rid_ko] = cohort_dsi_matrix(D_ko, speeds, mask_ko);
[R_wt, ur_wt] = replicate_means(Y_wt, rid_wt);                % retinas x speeds
[R_ko, ur_ko] = replicate_means(Y_ko, rid_ko);

hr = repmat('=', 1, 78);
fprintf('\n%s\nFINAL: DSI vs grating speed, %s vs %s\n%s\n', hr, label_wt, label_ko, hr);
fprintf('DSI: (pref - null)/(pref + null), peak of trial-mean dF/F during motion\n');
fprintf('Cohort: DSp < %.2g & DSI > %.2g at %g Hz (%g um/s), same cells at all speeds\n', ...
    DSp_thr, DSI_thr, sel_speed, sel_speed * spatial_period_um);
fprintf('  %s: %4d cells, %d retinas (cells per retina: %s)\n', label_wt, size(Y_wt, 1), ...
    numel(ur_wt), mat2str(arrayfun(@(r) sum(rid_wt == r), ur_wt)'));
fprintf('  %s: %4d cells, %d retinas (cells per retina: %s)\n', label_ko, size(Y_ko, 1), ...
    numel(ur_ko), mat2str(arrayfun(@(r) sum(rid_ko == r), ur_ko)'));

fprintf('\nMean DSI per retina (mean +/- SEM over retinas)\n');
fprintf('  %-8s %-6s | %-15s | %-15s\n', 'um/s', 'Hz', label_wt, label_ko);
for s = 1:nS
    fprintf('  %-8g %-6g | %.3f +/- %.3f | %.3f +/- %.3f\n', speed_um(s), speeds(s), ...
        mean(R_wt(:, s), 'omitnan'), sem(R_wt(:, s)), mean(R_ko(:, s), 'omitnan'), sem(R_ko(:, s)));
end

%% --- 1. main test: retina-level LMM ---
Tr = retina_long(R_wt, ur_wt, R_ko, ur_ko, speeds, label_wt, label_ko);
% effects coding -> genotype / speed terms are true main effects (with the
% default reference coding they would be simple effects at the first level)
lme = fitlme(Tr, 'value ~ genotype*speed + (1|retina)', ...
    'DummyVarCoding', 'effects', 'FitMethod', 'REML');
A = anova(lme, 'DFMethod', 'satterthwaite');
[psi, mse] = covarianceParameters(lme);
fprintf('\n1. MAIN TEST — retina-level LMM: DSI ~ genotype*speed + (1|retina)\n');
fprintf('   REML, effects coding, Satterthwaite DF\n');
fprintf('   (%d observations: %d %s + %d %s retinas x %d speeds)\n', height(Tr), ...
    numel(ur_wt), label_wt, numel(ur_ko), label_ko, nS);
for k = 2:height(A)   % skip intercept
    fprintf('   %-16s F(%d, %.1f) = %6.2f, p = %s\n', string(A.Term(k)), A.DF1(k), A.DF2(k), ...
        A.FStat(k), fmt_p(A.pValue(k)));
end
fprintf('   random effects: retina SD = %.3f, residual SD = %.3f\n', sqrt(psi{1}), sqrt(mse));
p_int = A.pValue(contains(string(A.Term), ':'));   % genotype x speed term

%% --- 2. per speed: hierarchical bootstrap ---
rng(rng_seed);
B_wt = hier_boot_means(Y_wt, rid_wt, n_boot);
B_ko = hier_boot_means(Y_ko, rid_ko, n_boot);
d_obs  = mean(R_wt, 1, 'omitnan') - mean(R_ko, 1, 'omitnan');
d_boot = B_wt - B_ko;
ci_d   = prctile(d_boot, [2.5 97.5], 1);
p_boot = boot_p(d_boot);

%% --- 2b. per speed: exact permutation test on retina means (-> stars) ---
[p_perm, n_perm] = perm_test_means(R_wt, R_ko);
q_perm = fdr_bh(p_perm);

%% --- 3. per speed: cell-level LMM DSI ~ genotype + (1|retina) ---
Tc = cell_long(Y_wt, rid_wt, Y_ko, rid_ko, speeds, label_wt, label_ko);
p_lmm = nan(1, nS);  b_lmm = p_lmm;  se_lmm = p_lmm;
for s = 1:nS
    m = fitlme(Tc(Tc.speed_cycs == speeds(s), :), 'value ~ genotype + (1|retina)', ...
        'FitMethod', 'REML');
    [b, nm, st] = fixedEffects(m, 'DFMethod', 'satterthwaite');
    k = strcmp(nm.Name, ['genotype_' label_ko]);
    b_lmm(s) = b(k);  se_lmm(s) = st.SE(k);  p_lmm(s) = st.pValue(k);
end
q_lmm = fdr_bh(p_lmm);

%% --- 4. per speed: ranksum on retina means + Cohen's d ---
p_rs = nan(1, nS);  d_coh = p_rs;
for s = 1:nS
    a = R_wt(isfinite(R_wt(:, s)), s);  b = R_ko(isfinite(R_ko(:, s)), s);
    p_rs(s) = ranksum(a, b);
    sp = sqrt(((numel(a) - 1) * var(a) + (numel(b) - 1) * var(b)) / (numel(a) + numel(b) - 2));
    d_coh(s) = (mean(a) - mean(b)) / sp;
end
q_rs = fdr_bh(p_rs);

fprintf('\n2b. PER SPEED — exact permutation test on retina means (%d permutations), BH-FDR -> stars\n', n_perm);
fprintf('   %-6s | %-8s | %-8s | %-8s | %s\n', 'um/s', 'dDSI', 'p', 'BH q', 'stars');
for s = 1:nS
    fprintf('   %-6g | %+.3f   | %-8s | %-8s | %s\n', speed_um(s), d_obs(s), ...
        fmt_p(p_perm(s)), fmt_p(q_perm(s)), stars(q_perm(s)));
end

fprintf('\n2-4. PER SPEED (%s - %s), supporting tests\n', label_wt, label_ko);
fprintf('   2 = hierarchical bootstrap (retina > cell, %d resamples): dDSI [95%% CI], p\n', n_boot);
fprintf('   3 = cell-level LMM DSI ~ genotype + (1|retina): beta_%s +/- SE, p (BH q)\n', label_ko);
fprintf('   4 = ranksum on retina means, p (BH q); Cohen''s d on retina means\n');
fprintf('   %-6s | %-31s | %-34s | %-16s | %-5s\n', 'um/s', '2: dDSI [95% CI], p', ...
    '3: beta_KO +/- SE, p (q)', '4: ranksum p (q)', 'd');
for s = 1:nS
    fprintf('   %-6g | %.3f [%6.3f, %.3f], %-7s | %+.3f +/- %.3f, %-7s (%-6s) | %-7s (%-6s) | %.2f\n', ...
        speed_um(s), d_obs(s), ci_d(1, s), ci_d(2, s), fmt_p(p_boot(s)), ...
        b_lmm(s), se_lmm(s), fmt_p(p_lmm(s)), fmt_p(q_lmm(s)), ...
        fmt_p(p_rs(s)), fmt_p(q_rs(s)), d_coh(s));
end

%% --- 5. decline with speed: slope of DSI vs log2(speed) per genotype ---
% Retina-level LMM on speeds >= sel_speed:  DSI ~ x*genotype + (1|retina),
% x = log2(speed) -> slope = DSI change per doubling of speed.
% Cells were SELECTED at sel_speed, so DSI there is inflated (regression to
% the mean). The same model on speeds > sel_speed only (selection speed
% excluded) checks that the decline is not a selection artefact.
fprintf('\n5. DECLINE WITH SPEED — retina-level LMM: DSI ~ log2(speed)*genotype + (1|retina)\n');
fprintf('   slope = change in DSI per doubling of speed\n');
Tn = Tr;
Tn.spd_hz = str2double(string(Tr.speed));
Tn.x = log2(Tn.spd_hz);
ranges = {Tn.spd_hz >= sel_speed - 1e-9, 'incl. selection speed'; ...
          Tn.spd_hz >  sel_speed + 1e-9, 'selection speed excluded'};
for k = 1:size(ranges, 1)
    Tk = Tn(ranges{k, 1}, :);
    um = unique(Tk.spd_hz)' * spatial_period_um;
    m = fitlme(Tk, 'value ~ x*genotype + (1|retina)', 'FitMethod', 'REML');
    [b, nm, st] = fixedEffects(m, 'DFMethod', 'satterthwaite');
    i_x = strcmp(nm.Name, 'x');
    i_int = contains(nm.Name, ':');                                % slope x genotype term
    assert(sum(i_x) == 1 && sum(i_int) == 1, 'unexpected coefficient names: %s', strjoin(nm.Name, ', '));
    H = double(i_x | i_int)';                                      % KO slope = x + x:KO
    p_ko = coefTest(m, H, 0, 'DFMethod', 'satterthwaite');
    se_ko = sqrt(H * m.CoefficientCovariance * H');
    fprintf('   %s, %s um/s:\n', ranges{k, 2}, strjoin(string(um), '-'));
    fprintf('     %s slope: %+.3f +/- %.3f per doubling, p = %s\n', label_wt, b(i_x), st.SE(i_x), fmt_p(st.pValue(i_x)));
    fprintf('     %s slope: %+.3f +/- %.3f per doubling, p = %s\n', label_ko, H * b, se_ko, fmt_p(p_ko));
    fprintf('     difference (%s - %s): %+.3f +/- %.3f, p = %s\n', label_ko, label_wt, ...
        b(i_int), st.SE(i_int), fmt_p(st.pValue(i_int)));
end

fprintf('\nSummary: genotype x speed interaction p = %s (retina-level LMM).\n', fmt_p(p_int));
fprintf('Stars (permutation, BH q): %s\n', strjoin(compose('%g um/s %s', speed_um', ...
    string(arrayfun(@(p) stars(p), q_perm, 'UniformOutput', false))'), ', '));
fprintf('%s\n', hr);

%% --- figure ---
xg = log2(speed_um);   % evenly spaced doublings
fig = figure('Name', 'DSI vs speed', 'Color', 'w', 'Position', [100 100 640 300], ...
    'Visible', fig_vis);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

% left: DSI per retina
ax1 = nexttile(tl);  hold(ax1, 'on');
light_wt = 0.85 * [1 1 1];
light_ko = 0.75 * [1 1 1] + 0.25 * col_ko;
plot(ax1, xg, R_wt', '-', 'Color', [light_wt 0.8], 'LineWidth', 0.5, 'HandleVisibility', 'off');
plot(ax1, xg, R_ko', '-', 'Color', [light_ko 0.5], 'LineWidth', 0.5, 'HandleVisibility', 'off');
mu_wt = mean(R_wt, 1, 'omitnan');  se_wt = sem(R_wt);
mu_ko = mean(R_ko, 1, 'omitnan');  se_ko = sem(R_ko);
h_wt = errorbar(ax1, xg, mu_wt, se_wt, '-o', 'Color', col_wt, 'MarkerFaceColor', col_wt, ...
    'MarkerSize', 4, 'LineWidth', 1.5, 'CapSize', 3);
h_ko = errorbar(ax1, xg, mu_ko, se_ko, '-o', 'Color', col_ko, 'MarkerFaceColor', col_ko, ...
    'MarkerSize', 4, 'LineWidth', 1.5, 'CapSize', 3);
y_top = max([mu_wt + se_wt; mu_ko + se_ko], [], 1);
for s = 1:nS
    if q_perm(s) < 0.05
        text(ax1, xg(s), y_top(s) + 0.01, stars(q_perm(s)), 'FontSize', 14, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    else
        text(ax1, xg(s), y_top(s) + 0.015, 'n.s.', 'FontSize', 9, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end
hold(ax1, 'off');
legend(ax1, [h_wt h_ko], {label_wt, label_ko}, 'Location', 'southwest', 'Box', 'off', 'FontSize', 9);
ylabel(ax1, 'Average DSI per retina');
xlabel(ax1, 'Grating speed (\mum/s)');
style_ax(ax1, xg, speed_um);

% right: bootstrap ΔDSI
ax2 = nexttile(tl);  hold(ax2, 'on');
yline(ax2, 0, ':', 'Color', [0.4 0.4 0.4]);
for s = 1:nS
    b = d_boot(isfinite(d_boot(:, s)), s);
    [f, yi] = ksdensity(b);
    f = f / max(f) * 0.35;
    fill(ax2, [xg(s), xg(s) + f, xg(s)], [yi(1), yi, yi(end)], [0.6 0.6 0.6], ...
        'EdgeColor', 'none', 'FaceAlpha', 0.5);
    plot(ax2, [xg(s) xg(s)], ci_d(:, s), 'k-', 'LineWidth', 1.5);
    plot(ax2, xg(s), d_obs(s), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
    if q_perm(s) < 0.05
        text(ax2, xg(s), ci_d(2, s), stars(q_perm(s)), 'FontSize', 14, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end
hold(ax2, 'off');
ylim(ax2, [-0.2 0.4]);
ylabel(ax2, sprintf('\\DeltaDSI (%s − %s)', label_wt, label_ko));
xlabel(ax2, 'Grating speed (\mum/s)');
style_ax(ax2, xg, speed_um);

exportgraphics(fig, fullfile(save_dir, 'dsi_vs_speed_both.pdf'), 'ContentType', 'vector');
exportgraphics(ax1, fullfile(save_dir, 'dsi_per_retina.pdf'), 'ContentType', 'vector');
exportgraphics(ax2, fullfile(save_dir, 'delta_dsi_bootstrap.pdf'), 'ContentType', 'vector');
if ~show_figs, close(fig); end
fprintf('Saved figures and stats.txt to %s\n', save_dir);

%% ===================== local functions =====================

function mask = ds_mask_at_speed(D, speed, dsp_thr, dsi_thr)
    tag = speed_to_tag(speed);
    dsi = D.(['DSI_grating_' tag])(:);
    dsp = D.(['DSp_grating_' tag])(:);
    mask = dsp < dsp_thr & dsi > dsi_thr & isfinite(dsi) & isfinite(dsp);
end

function [Y, rid] = cohort_dsi_matrix(D, speeds, mask)
% Y(c, s) = DSI of cohort cell c at speeds(s); rid = retina id.
    rid_all = string(D.retina_id(:));
    keep = mask(:) & ~(ismissing(rid_all) | rid_all == "" | rid_all == "NaN");
    Y = nan(sum(keep), numel(speeds));
    for s = 1:numel(speeds)
        d = D.(['DSI_grating_' speed_to_tag(speeds(s))])(:);
        Y(:, s) = d(keep);
    end
    rid = rid_all(keep);
end

function [M, u] = replicate_means(Y, rid)
% M(r, s) = mean DSI of retina r at speed s.
    u = unique(rid);
    M = nan(numel(u), size(Y, 2));
    for k = 1:numel(u)
        M(k, :) = mean(Y(rid == u(k), :), 1, 'omitnan');
    end
end

function B = hier_boot_means(Y, rid, n_boot)
% Retinas with replacement, then cells with replacement within each drawn
% retina. B(b, s) = mean of retina means.
    [~, ~, g] = unique(rid);
    cells_of = accumarray(g, (1:numel(g))', [], @(v) {v});
    nR = numel(cells_of);
    B = nan(n_boot, size(Y, 2));
    for b = 1:n_boot
        draw = randi(nR, nR, 1);
        M = nan(nR, size(Y, 2));
        for k = 1:nR
            c = cells_of{draw(k)};
            M(k, :) = mean(Y(c(randi(numel(c), numel(c), 1)), :), 1, 'omitnan');
        end
        B(b, :) = mean(M, 1, 'omitnan');
    end
end

function p = boot_p(B)
% Two-sided bootstrap p for H0: difference = 0 (min 1/n_boot).
    n = sum(isfinite(B), 1);
    p = 2 * min(sum(B <= 0, 1), sum(B >= 0, 1)) ./ n;
    p = max(min(p, 1), 1 ./ n);
end

function [p, n_perm] = perm_test_means(R_wt, R_ko)
% Exact two-sided permutation test per speed on retina means: every split of
% the pooled retinas into groups of the original sizes; statistic = difference
% of group means. Retinas with NaN at a speed are dropped for that speed.
    nS = size(R_wt, 2);
    p = nan(1, nS);  n_perm = nan;
    for s = 1:nS
        a = R_wt(isfinite(R_wt(:, s)), s);  b = R_ko(isfinite(R_ko(:, s)), s);
        v = [a; b];  nA = numel(a);  nT = numel(v);
        C = nchoosek(1:nT, nA);
        W = false(size(C, 1), nT);
        W(sub2ind(size(W), repmat((1:size(C, 1))', 1, nA), C)) = true;
        d = (W * v) / nA - (~W * v) / (nT - nA);
        obs = mean(a) - mean(b);
        p(s) = mean(abs(d) >= abs(obs) - 1e-12);
        n_perm = size(C, 1);
    end
end

function T = retina_long(R_wt, u_wt, R_ko, u_ko, speeds, label_wt, label_ko)
    [val, spd, geno, ret] = deal([], [], strings(0, 1), strings(0, 1));
    G = {R_wt, u_wt, label_wt; R_ko, u_ko, label_ko};
    for g = 1:2
        R = G{g, 1};
        for r = 1:size(R, 1)
            for s = 1:numel(speeds)
                if ~isfinite(R(r, s)), continue; end
                val(end + 1, 1) = R(r, s); %#ok<AGROW>
                spd(end + 1, 1) = speeds(s); %#ok<AGROW>
                geno(end + 1, 1) = G{g, 3}; %#ok<AGROW>
                ret(end + 1, 1) = G{g, 3} + "_" + G{g, 2}(r); %#ok<AGROW>
            end
        end
    end
    T = table(val, categorical(spd), categorical(geno, {label_wt, label_ko}), categorical(ret), ...
        'VariableNames', {'value', 'speed', 'genotype', 'retina'});
end

function T = cell_long(Y_wt, rid_wt, Y_ko, rid_ko, speeds, label_wt, label_ko)
    G = {Y_wt, rid_wt, label_wt; Y_ko, rid_ko, label_ko};
    T = table();
    for g = 1:2
        Y = G{g, 1};
        [ci, si] = ndgrid(1:size(Y, 1), 1:numel(speeds));
        v = Y(sub2ind(size(Y), ci(:), si(:)));
        ok = isfinite(v);
        Tg = table(v(ok), speeds(si(ok))', repmat(string(G{g, 3}), sum(ok), 1), ...
            G{g, 3} + "_" + G{g, 2}(ci(ok)), ...
            'VariableNames', {'value', 'speed_cycs', 'genotype', 'retina'});
        T = [T; Tg]; %#ok<AGROW>
    end
    T.genotype = categorical(T.genotype, {label_wt, label_ko});
    T.retina = categorical(T.retina);
end

function q = fdr_bh(p)
% Benjamini-Hochberg adjusted p-values
    q = nan(size(p));
    ok = isfinite(p);
    pv = p(ok);  n = numel(pv);
    [ps, o] = sort(pv(:));
    qs = min(1, cummin(ps .* n ./ (1:n)', 'reverse'));
    qq = nan(n, 1);  qq(o) = qs;
    q(ok) = qq;
end

function s = sem(X)
    n = sum(isfinite(X), 1);
    s = std(X, 0, 1, 'omitnan') ./ sqrt(n);
end

function s = stars(p)
    if p < 0.001,     s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = 'n.s.';
    end
end

function s = fmt_p(p)
    if ~isfinite(p),   s = 'NaN';
    elseif p < 0.001,  s = sprintf('%.1e', p);
    else,              s = sprintf('%.3f', p);
    end
end

function style_ax(ax, xg, speed_um)
    set(ax, 'XTick', xg, 'XTickLabel', string(speed_um), 'TickDir', 'out', ...
        'Box', 'off', 'FontSize', 10, 'LineWidth', 1, 'FontName', 'Arial');
    xlim(ax, [xg(1) - 0.4, xg(end) + 0.5]);
end

function tag = speed_to_tag(speed)
    tag = strrep(num2str(speed), '.', 'p');
end
