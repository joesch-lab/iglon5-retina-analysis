% load data
clear;
wt = load('<DATA_ROOT>/SACs_data/wt_rf_grouped_data.mat').sacs_data;
ko = load('<DATA_ROOT>/SACs_data/ko_rf_grouped_data.mat').sacs_data;

%% idx cells above dB >15 - good SNR as in Gupta 2023, Nature Neurosci

% --- WT: extract peak2noise_log from gaussian fit ---
is_ON_wt = zeros(1, numel(wt));
peak2noiselog_wt = zeros(1, numel(wt));
for ii = 1:numel(wt)
    g = wt(ii).gaussian_props;
    if isstruct(g) && isfield(g, 'peak2noise_log') && ~isempty(g.peak2noise_log)
        peak2noiselog_wt(ii) = g.peak2noise_log;
        is_ON_wt(ii) = wt(ii).is_ON;
    else
        peak2noiselog_wt(ii) = 0;
    end
end
is_ON_wt = logical(is_ON_wt);

% --- KO: extract peak2noise_log from gaussian fit ---
is_ON_ko = zeros(1, numel(ko));
peak2noiselog_ko = zeros(1, numel(ko));
for ii = 1:numel(ko)
    g = ko(ii).gaussian_props;
    if isstruct(g) && isfield(g, 'peak2noise_log') && ~isempty(g.peak2noise_log)
        peak2noiselog_ko(ii) = g.peak2noise_log;
         is_ON_ko(ii) = ko(ii).is_ON;
    else
        peak2noiselog_ko(ii) = 0;
    end
end
is_ON_ko = logical(is_ON_ko);

% SNR threshold (dB > 15)
idx_wt_SNR = find(peak2noiselog_wt > 15);
idx_ko_SNR = find(peak2noiselog_ko > 15);

is_ON_wt = is_ON_wt(idx_wt_SNR);
is_ON_ko = is_ON_ko(idx_ko_SNR);
is_OFF_wt = ~is_ON_wt;
is_OFF_ko = ~is_ON_ko;


%% Plot chirp average (ON vs OFF SACs)
QI_thr = 0.4;  % thr Baden et al., 2016

chirp_wt = zeros(length(wt), size(wt(1).chirp_data_rep,1));
chirp_ko = zeros(length(ko), size(ko(1).chirp_data_rep,1));

chirp_wt_norm = zeros(length(wt), size(wt(1).chirp_data_rep,1));
chirp_ko_norm = zeros(length(ko), size(ko(1).chirp_data_rep,1));

qi_wt = nan(length(wt), 1);
qi_ko = nan(length(ko), 1);


% 
for i = 1:length(wt)
    chirpi = wt(i).chirp_data_rep;
    mean_chirpi = mean(chirpi,2);
    chirp_wt(i,:) = mean_chirpi;
    chirp_wt_norm(i,:) = wt(i).chirp_data_avg; % norm version
    % qi index
    num = std(mean(chirpi(:,2:6), 2), 1, 1).^2;
    den = mean(std(chirpi(:,2:6), 1, 1).^2, 2);
    qi_wt(i) = squeeze(num./den);
  
    
end

for i = 1:length(ko)
    chirpi = ko(i).chirp_data_rep;
    mean_chirpi = mean(chirpi,2);
    chirp_ko(i,:) = mean_chirpi;
    chirp_ko_norm(i,:) = ko(i).chirp_data_avg; % norm version
    % qi index
    num = std(mean(chirpi(:,2:6), 2), 1, 1).^2;
    den = mean(std(chirpi(:,2:6), 1, 1).^2, 2);
    qi_ko(i) = squeeze(num./den);
  
end

% indices of ON/OFF cells among SNR-selected cells
idx_wt_ON_chirp  = idx_wt_SNR(is_ON_wt);
idx_wt_OFF_chirp = idx_wt_SNR(is_OFF_wt);
idx_ko_ON_chirp  = idx_ko_SNR(is_ON_ko);
idx_ko_OFF_chirp = idx_ko_SNR(is_OFF_ko);

% QI-passing cells within SNR-selected ON/OFF groups

pass_qi_wt = qi_wt(idx_wt_SNR) > QI_thr;
pass_qi_ko = qi_ko(idx_ko_SNR) > QI_thr;

idx_wt_ON_QI  = idx_wt_SNR(is_ON_wt(:)  & pass_qi_wt(:));
idx_wt_OFF_QI = idx_wt_SNR(is_OFF_wt(:) & pass_qi_wt(:));
idx_ko_ON_QI  = idx_ko_SNR(is_ON_ko(:)  & pass_qi_ko(:));
idx_ko_OFF_QI = idx_ko_SNR(is_OFF_ko(:) & pass_qi_ko(:));


% % Plot per-FOV chirp and grand mean for WT and KO - ON cells
% figure;
% tiledlayout(2,1);
% 
% % WT ON
% nexttile; hold on;
% if ~isempty(idx_wt_ON_chirp)
%     plot(chirp_wt(idx_wt_ON_chirp,:)', 'Color', [0.7 0.7 1]);     % individual FOVs
%     plot(mean(chirp_wt(idx_wt_ON_chirp,:),1), 'k', 'LineWidth', 2);   % grand mean
% end
% xlabel('frames');
% ylabel('Response');
% title('WT chirp ON SACs');
% box off;
% 
% % KO ON
% nexttile; hold on;
% if ~isempty(idx_ko_ON_chirp)
%     plot(chirp_ko(idx_ko_ON_chirp,:)', 'Color', [1 0.7 0.7]);     % individual FOVs
%     plot(mean(chirp_ko(idx_ko_ON_chirp,:),1), 'r', 'LineWidth', 2);   % grand mean
% end
% xlabel('frames');
% ylabel('Response');
% title('KO chirp ON SACs');
% box off;
% 
% % Plot per-FOV chirp and grand mean for WT and KO - OFF cells
% figure;
% tiledlayout(2,1);
% 
% % WT OFF
% nexttile; hold on;
% if ~isempty(idx_wt_OFF_chirp)
%     plot(chirp_wt(idx_wt_OFF_chirp,:)', 'Color', [0.7 0.7 1]);     % individual FOVs
%     plot(mean(chirp_wt(idx_wt_OFF_chirp,:),1), 'k', 'LineWidth', 2);   % grand mean
% end
% xlabel('frames');
% ylabel('Response');
% title('WT chirp OFF SACs');
% box off;
% 
% % KO OFF
% nexttile; hold on;
% if ~isempty(idx_ko_OFF_chirp)
%     plot(chirp_ko(idx_ko_OFF_chirp,:)', 'Color', [1 0.7 0.7]);     % individual FOVs
%     plot(mean(chirp_ko(idx_ko_OFF_chirp,:),1), 'r', 'LineWidth', 2);   % grand mean
% end
% xlabel('frames');
% ylabel('Response');
% title('KO chirp OFF SACs');
% box off;
% 
% % Overlay grand means for ON and OFF separately
% figure;
% tiledlayout(2,1);
% 
% % ON grand means
% nexttile; hold on;
% if ~isempty(idx_wt_ON_chirp)
%     plot(mean(chirp_wt(idx_wt_ON_chirp,:),1), 'k', 'LineWidth', 2);
% end
% if ~isempty(idx_ko_ON_chirp)
%     plot(mean(chirp_ko(idx_ko_ON_chirp,:),1), 'r', 'LineWidth', 2);
% end
% xlabel('frames');
% ylabel('dF/F');
% title('Chirp  mean - ON SACs');
% box off;
% 
% % OFF grand means
% nexttile; hold on;
% if ~isempty(idx_wt_OFF_chirp)
%     plot(mean(chirp_wt(idx_wt_OFF_chirp,:),1), 'k', 'LineWidth', 2);
% end
% if ~isempty(idx_ko_OFF_chirp)
%     plot(mean(chirp_ko(idx_ko_OFF_chirp,:),1), 'r', 'LineWidth', 2);
% end
% xlabel('frames');
% ylabel('dF/F');
% title('Chirp  mean - OFF SACs');
% box off;

%% heatmap of all neurons
% 
% figure;
% imagesc(chirp_wt_norm(idx_wt_ON_chirp,:))
% colormap('redblue')
% colorbar;
% 
% 
% figure;
% imagesc(chirp_ko_norm(idx_ko_ON_chirp,:))
% colormap('redblue')
% colorbar;
% 
% 
% figure;
% plot(mean(chirp_wt_norm(idx_wt_ON_chirp,:)));
% hold on
% plot(mean(chirp_ko_norm(idx_ko_ON_chirp,:)));
% xlabel('frames')
% ylabel('Norm response')


%%  Correct chirp[ in KO - there is a shift in one of the recordings
% check which recording id is wrong
fov_ids = string({ko.rec_id});
[u_fov, ~, ic] = unique(fov_ids, 'stable');
figure('Name', 'KO chirp mean per recording');
hold on;
cols = lines(numel(u_fov));
for f = 1:numel(u_fov)
    idx_cells = find(fov_ids == u_fov(f));
    idx_plot  = intersect(idx_cells, idx_ko_ON_chirp);  % or idx_ko_ON_QI
    if isempty(idx_plot), continue; end
    m = mean(chirp_ko_norm(idx_plot, :), 1);
    plot(m, 'Color', cols(f,:), 'LineWidth', 2, ...
        'DisplayName', sprintf('%s (n=%d)', u_fov(f), numel(idx_plot)));
end
xlabel('frames'); ylabel('norm activity');
title('KO ON chirp mean per rec\_id');
legend('Location', 'best');
style_axes();


bad_rec = "20251218-173851";   % your shifted rec_id
lag_manual = 5;               % negative = shift earlier



idx_bad = find(strcmp({ko.rec_id}, bad_rec));
for ii = 1:numel(idx_bad)
    i = idx_bad(ii);
    chirp_ko_norm(i,:) = shift_chirp_trace(chirp_ko_norm(i,:), lag_manual);
    chirp_ko(i,:) =  shift_chirp_trace(chirp_ko(i,:), lag_manual);
end


% after shifting
figure;
imagesc(chirp_ko(idx_ko_ON_chirp,:))
colormap('redblue')
colorbar;
style_axes();


%% Plot chirp with QI selection (Baden et al., 2016)
 

fprintf('QI > %.2f | WT ON: %d/%d | WT OFF: %d/%d | KO ON: %d/%d | KO OFF: %d/%d\n', ...
    QI_thr, ...
    numel(idx_wt_ON_QI),  numel(idx_wt_ON_chirp), ...
    numel(idx_wt_OFF_QI), numel(idx_wt_OFF_chirp), ...
    numel(idx_ko_ON_QI),  numel(idx_ko_ON_chirp), ...
    numel(idx_ko_OFF_QI), numel(idx_ko_OFF_chirp));

% load stimulus waveform
if isfile('chirps/chirp_waveform.mat')
    load('chirps/chirp_waveform.mat');
elseif isfile('chirp_waveform.mat')
    load('chirp_waveform.mat');
else
  warning('chirp_waveform.mat not found. Run reconstructChirp.m first.');
  chirp_waveform = [];
end

% --- QI distribution ---
figure('Name', 'Chirp QI distribution');
tiledlayout(1,2);

nexttile; hold on;
histogram(qi_wt(idx_wt_SNR), 20, 'FaceColor', [0.7 0.7 1], 'EdgeColor', 'none','Normalization','cdf' );
xline(QI_thr, 'r--', 'LineWidth', 2);
xlabel('QI'); ylabel('cdf');
title('WT');
style_axes();

nexttile; hold on;
histogram(qi_ko(idx_ko_SNR), 20, 'FaceColor', [1 0.7 0.7], 'EdgeColor', 'none','Normalization','cdf');
xline(QI_thr, 'r--', 'LineWidth', 2);
xlabel('QI'); ylabel('cdf');
title('KO');
style_axes();

% % --- ON SACs: mean +/- std, QI-passing only ---
% figure('Name', 'Chirp ON SACs (QI selected)');
% tiledlayout(2,1);
% 
% nexttile; hold on;
% if ~isempty(idx_wt_ON_QI)
%     stdshade(chirp_wt(idx_wt_ON_QI,:), 0.3, 'k');
% end
% if ~isempty(idx_ko_ON_QI)
%     stdshade(chirp_ko(idx_ko_ON_QI,:), 0.3, 'r');
% end
% ylabel('norm activity');
% title(sprintf('ON SACs with QI > %.2f', QI_thr));
% legend('WT', '', 'KO', '', 'Location', 'best');
% box off;
% 
% nexttile; hold on;
% if ~isempty(chirp_waveform)
%     plot(chirp_waveform, 'k', 'LineWidth', 1.5);
% end
% xlabel('frames');
% ylabel('stim');
% title('Chirp stimulus');
% box off;
% 
% % --- OFF SACs: mean +/- std, QI-passing only ---
% figure('Name', 'Chirp OFF SACs (QI selected)');
% tiledlayout(2,1);
% 
% nexttile; hold on;
% if ~isempty(idx_wt_OFF_QI)
%     stdshade(chirp_wt_norm(idx_wt_OFF_QI,:), 0.3, 'k');
% end
% if ~isempty(idx_ko_OFF_QI)
%     stdshade(chirp_ko_norm(idx_ko_OFF_QI,:), 0.3, 'r');
% end
% ylabel('norm activity');
% title(sprintf('OFF SACs with QI > %.2f', QI_thr));
% legend('WT', '', 'KO', '', 'Location', 'best');
% box off;
% 
% nexttile; hold on;
% if ~isempty(chirp_waveform)
%     plot(chirp_waveform, 'k', 'LineWidth', 1.5);
% end
% xlabel('frames');
% ylabel('stim');
% title('Chirp stimulus');
% box off;
% 
% % --- Overlay WT vs KO grand means (ON and OFF), QI-passing only ---
% figure('Name', 'Chirp grand means (QI selected)');
% tiledlayout(2,1);
% 
% nexttile; hold on;
% if ~isempty(idx_wt_ON_QI)
%     plot(mean(chirp_wt(idx_wt_ON_QI,:), 1), 'k', 'LineWidth', 2);
% end
% if ~isempty(idx_ko_ON_QI)
%     plot(mean(chirp_ko(idx_ko_ON_QI,:), 1), 'r', 'LineWidth', 2);
% end
% xlabel('frames'); ylabel('dF/F');
% title(sprintf('ON SACs, QI > %.2f', QI_thr));
% legend('WT', 'KO', 'Location', 'best');
% box off;
% 
% nexttile; hold on;
% if ~isempty(idx_wt_OFF_QI)
%     plot(mean(chirp_wt(idx_wt_OFF_QI,:), 1), 'k', 'LineWidth', 2);
% end
% if ~isempty(idx_ko_OFF_QI)
%     plot(mean(chirp_ko(idx_ko_OFF_QI,:), 1), 'r', 'LineWidth', 2);
% end
% xlabel('frames'); ylabel('dF/F');
% title(sprintf('OFF SACs, QI > %.2f', QI_thr));
% legend('WT', 'KO', 'Location', 'best');
% box off;


%% Plot chirp average response per retina (ON, QI-passing)

% build retina_id if not already present
wt = add_retina_id_if_missing(wt);
ko = add_retina_id_if_missing(ko);

figure('Name', 'Chirp grand means per retina');
hold on;

% WT: one line per retina (black/gray)
plot_chirp_means_per_retina(wt, chirp_wt, idx_wt_ON_QI, [0 0 0], 0.25);

% KO: one line per retina (red)
plot_chirp_means_per_retina(ko, chirp_ko, idx_ko_ON_QI, [1 0 0], 0.25);

xlabel('frames');
ylabel('dF/F');
title(sprintf('ON SACs per retina, QI > %.2f', QI_thr));
legend({'WT retinas', 'KO retinas'}, 'Location', 'best');
style_axes();


%% Plot chirp as a heatmap and normalised

% Define the number of levels (e.g., 256)
n = 256;

% Linearly decrease all three RGB channels from 1 (white) to 0 (black)
grayMap = linspace(1, 0, n)';
customGrayMap = [grayMap, grayMap, grayMap];


figure;
imagesc(chirp_wt_norm(idx_wt_ON_QI,:))
colormap(redMap)
title('WT')
ylim([0,60])
colorbar;
style_axes();

figure;
imagesc(chirp_ko_norm(idx_ko_ON_QI,:))
colormap(redMap)
ylim([0,60])
title('KO')
colorbar;
style_axes();

%  same but sorted
wt_to_plot = chirp_wt_norm(idx_wt_ON_QI,:);
ko_to_plot = chirp_ko_norm(idx_ko_ON_QI,:);

% sort 
mm_wt = mean(wt_to_plot(:,200:250),2);
mm_ko = mean(ko_to_plot(:,200:250),2);
[~, idx_wt] = sort(mm_wt, 'descend');
[~, idx_ko] = sort(mm_ko, 'descend');

% Plot
figure;
imagesc(wt_to_plot(idx_wt,:))
colormap(customGrayMap)
title('WT')
ylim([0,60])
colorbar;
caxis([0 1]); 
style_axes();

figure;
imagesc(ko_to_plot(idx_ko,:))
colormap(customGrayMap)
ylim([0,60])
title('KO')
colorbar;
caxis([0 1]); 
style_axes();


%% For every neuron quantify:
% peak ON 1, peak ON 2
% bin and quantify amplitude part
% bin and quantify frequancy part
% for ON 1 and 2 make a boxplot with scatter points color coded by retina
% for amplitude and frequency make a plot of the average as a line and
% scatter points per retina color coded

% --- which cells to analyze (ON SACs, QI-passing) ---
wt = add_retina_id_if_missing(wt);   % must be BEFORE filtering
ko = add_retina_id_if_missing(ko);

min_cells_per_retina = 5;

[idx_wt_use, info_wt] = filter_cells_by_retina_count(wt, idx_wt_ON_QI, min_cells_per_retina);
[idx_ko_use, info_ko] = filter_cells_by_retina_count(ko, idx_ko_ON_QI, min_cells_per_retina);

fprintf('\n=== Retina filter: >= %d cells ===\n', min_cells_per_retina);
disp(info_wt);
disp(info_ko);

% --- chirp phase windows (10 Hz; verify on chirp_waveform once) ---
epochs.baseline1 = 1:29;
epochs.ON1       = 20:32;    % first white flash
epochs.baseline2 = 30:59;
epochs.ON2       = 60:79;    % second white flash
epochs.amp       = 80:164;   % amplitude-modulated section
epochs.freq      = 180:262;  % frequency-modulated section
n_amp_bins  = 4;   % bins within amplitude epoch
n_freq_bins = 4;   % bins within frequency epoch
% quantify WT
feat_wt = quantify_chirp_features(wt, chirp_wt, idx_wt_use, epochs, n_amp_bins, n_freq_bins, 'WT');
% quantify KO (use lag-corrected matrix if you applied it)
feat_ko = quantify_chirp_features(ko, chirp_ko, idx_ko_use, epochs, n_amp_bins, n_freq_bins, 'KO');
% combine for plotting
feat_all = [feat_wt; feat_ko];
%
% figure
% imagesc(chirp_ko_norm)
% hold on
% xline(epochs.ON1, 'r')
% xline(epochs.ON2, 'b')
% xline(epochs.amp, 'k')
% xline(epochs.freq, 'm')
%%
% ============================================================
% PLOT 1: ON1 and ON2 — boxplot + scatter colored by retina
% ============================================================
figure('Name', 'Chirp peaks ON1 / ON2');
tiledlayout(1,2);
plot_peak_box_with_retina_scatter(feat_all, 'peak_ON1', 'Peak ON 1');
plot_peak_box_with_retina_scatter(feat_all, 'peak_ON2', 'Peak ON 2');

figure('Name', 'Chirp peaks per retina');
tiledlayout(1,2);
plot_peak_by_retina(feat_all, 'peak_ON1', 'Peak ON 1');
plot_peak_by_retina(feat_all, 'peak_ON2', 'Peak ON 2');
%% ============================================================
% PLOT 2: Amplitude and frequency — mean line + retina scatter
% ============================================================

% quantify WT
feat_wt_norm = quantify_chirp_features(wt, chirp_wt_norm, idx_wt_use, epochs, n_amp_bins, n_freq_bins, 'WT');
% quantify KO (use lag-corrected matrix if you applied it)
feat_ko_norm = quantify_chirp_features(ko, chirp_ko_norm, idx_ko_use, epochs, n_amp_bins, n_freq_bins, 'KO');
% combine for plotting
feat_all_norm = [feat_wt_norm; feat_ko_norm];
%
figure('Name', 'Chirp amplitude / frequency bins', 'Color', 'w');
tiledlayout(1,2);
plot_binned_epoch_by_retina(feat_all_norm, 'amp_bins',  'Amplitude modulation');
plot_binned_epoch_by_retina(feat_all_norm, 'freq_bins', 'Frequency modulation');


% %% optional: overlay stimulus epochs for sanity check
% if exist('chirp_waveform','var') && ~isempty(chirp_waveform)
%     figure('Name', 'Chirp epoch check');
%     plot(chirp_waveform, 'k', 'LineWidth', 1.5); hold on;
%     yL = ylim;
%     add_epoch_patch(epochs.ON1*10,       yL, [1 0.6 0.6]);
%     add_epoch_patch(epochs.ON2*10,       yL, [0.6 0.6 1]);
%     add_epoch_patch(epochs.amp*10,       yL, [0.6 1 0.6]);
%     add_epoch_patch(epochs.freq*10,      yL, [1 0.9 0.6]);
%     xlabel('frames'); ylabel('stim'); title('Verify epoch windows'); box off;
% end

%% Statistical tests (retina = replicate)
% fprintf('\n=== Chirp stats (Wilcoxon rank-sum on per-retina means) ===\n');
% 
% stats_on1 = compare_retinas_wt_ko(feat_all, 'peak_ON1');
% stats_on2 = compare_retinas_wt_ko(feat_all, 'peak_ON2');
% stats_amp = compare_retinas_wt_ko(feat_all, 'amp_bins', 'mean');   % mean across bins
% stats_freq = compare_retinas_wt_ko(feat_all, 'freq_bins', 'mean');
% 
% print_chirp_stat(stats_on1,  'Peak ON1');
% print_chirp_stat(stats_on2,  'Peak ON2');
% print_chirp_stat(stats_amp,  'Amplitude modulation (mean across bins)');
% print_chirp_stat(stats_freq, 'Frequency modulation (mean across bins)');
% 
% % optional: also test AUC instead of mean
% stats_amp_auc  = compare_retinas_wt_ko(feat_all, 'amp_bins',  'auc');
% stats_freq_auc = compare_retinas_wt_ko(feat_all, 'freq_bins', 'auc');
% print_chirp_stat(stats_amp_auc,  'Amplitude modulation (AUC)');
% print_chirp_stat(stats_freq_auc, 'Frequency modulation (AUC)');


%% 
% Cell-level ranksum treats cells as independent — do not report.
% Use the Satterthwaite LME (and retina-mean ranksum) below instead.

%% Per-bin WT vs KO stats + FDR correction (retina means)

% --- frequency epoch ---
results_freq = compare_bins_with_fdr(feat_all_norm, 'freq_bins', 'Frequency');

% --- amplitude epoch ---
results_amp = compare_bins_with_fdr(feat_all_norm, 'amp_bins', 'Amplitude');

% optional: FDR across ALL bins together (20 tests)
results_all = combine_bin_results(results_freq, results_amp);
results_all.q_global = fdr_bh(results_all.p);

disp(results_freq);
disp(results_amp);

%% Per-bin WT vs KO stats + FDR correction (cells)
% Skipped: cells are not independent. Report LME Satterthwaite / retina ranksum.


%% Statistics: mixed model for Peak ON1, amplitude bins, frequency bins

% Peak ON1: unnormalized, one test
[y_wt, ret_wt] = get_peak_data(feat_all, 'peak_ON1', 'WT');
[y_ko, ret_ko] = get_peak_data(feat_all, 'peak_ON1', 'KO');
lme_on1 = fit_geno_lme(y_wt, y_ko, ret_wt, ret_ko);
print_lme_geno(lme_on1, 'Peak ON1 (cells nested in retina)');

% Amplitude / frequency bins: normalized, LME per bin + FDR
lme_amp  = compare_bins_lme(feat_all_norm, 'amp_bins',  'Amplitude');
lme_freq = compare_bins_lme(feat_all_norm, 'freq_bins', 'Frequency');

%% Confirmatory stats: retina-mean ranksum (not cells)
% ON1/ON2: unnormalized (feat_all). Amp/freq bins: peak-normalized (feat_all_norm).
% Star bins only if q_FDR < 0.05 (BH within that epoch).

fprintf('\n=== Chirp stats (Mann–Whitney on per-retina means) ===\n');

stats_on1 = compare_retinas_wt_ko(feat_all, 'peak_ON1');
stats_on2 = compare_retinas_wt_ko(feat_all, 'peak_ON2');
print_chirp_stat(stats_on1, 'Peak ON1 (raw dF/F)');
print_chirp_stat(stats_on2, 'Peak ON2 (raw dF/F)');

fprintf('  Peak ON1 retina means: WT = '); disp(stats_on1.m_wt');
fprintf('  Peak ON1 retina means: KO = '); disp(stats_on1.m_ko');

% Per-bin ranksum + BH (4 tests per epoch)
results_amp  = compare_bins_with_fdr(feat_all_norm, 'amp_bins',  'Amplitude');
results_freq = compare_bins_with_fdr(feat_all_norm, 'freq_bins', 'Frequency');

disp(results_amp);
disp(results_freq);

%%
wt = add_retina_id_if_missing(wt);
ko = add_retina_id_if_missing(ko);

min_cells_per_retina = 5;   % same rule as your stats
col_wt = [0 0 0];
col_ko = [144 0 0] / 255;   % #900000

% use filtered indices for consistency with stats
Mret_wt_raw  = get_chirp_matrix_per_retina(wt, chirp_wt,      idx_wt_use, min_cells_per_retina);
Mret_ko_raw  = get_chirp_matrix_per_retina(ko, chirp_ko,      idx_ko_use, min_cells_per_retina);
Mret_wt_norm = get_chirp_matrix_per_retina(wt, chirp_wt_norm, idx_wt_use, min_cells_per_retina);
Mret_ko_norm = get_chirp_matrix_per_retina(ko, chirp_ko_norm, idx_ko_use, min_cells_per_retina);

% --- RAW ΔF/F ---
figure('Name', 'Chirp ON SACs (per-retina SEM)');
tiledlayout(2,1);

nexttile; hold on;
if ~isempty(Mret_wt_raw)
    stdshade(Mret_wt_raw, 0.3, col_wt);
end
if ~isempty(Mret_ko_raw)
    stdshade(Mret_ko_raw, 0.3, col_ko);
end
ylabel('ΔF/F');
title(sprintf('ON SACs, QI > %.2f (mean \\pm SEM across retinas)', QI_thr));
legend('WT', '', 'KO', '', 'Location', 'best');
style_axes();

nexttile; hold on;
if ~isempty(chirp_waveform)
    plot(chirp_waveform, 'k', 'LineWidth', 1.5);
end
xlabel('frames'); ylabel('stim');
title('Chirp stimulus');
style_axes();

% --- NORMALIZED ---
figure('Name', 'Chirp ON SACs normalized (per-retina SEM)');
tiledlayout(2,1);

nexttile; hold on;
if ~isempty(Mret_wt_norm)
    stdshade(Mret_wt_norm, 0.3, col_wt);
end
if ~isempty(Mret_ko_norm)
    stdshade(Mret_ko_norm, 0.3, col_ko);
end
ylabel('Normalized response');
title(sprintf('ON SACs normalized, QI > %.2f (mean \\pm SEM across retinas)', QI_thr));
legend('WT', '', 'KO', '', 'Location', 'best');
style_axes();

nexttile; hold on;
if ~isempty(chirp_waveform)
    plot(chirp_waveform, 'k', 'LineWidth', 1.5);
end
xlabel('frames'); ylabel('stim');
title('Chirp stimulus');
style_axes();
% %%
% plot_binned_epoch_by_cell(feat_all_norm, 'amp_bins',  'Amplitude modulation');
% plot_binned_epoch_by_cell(feat_all_norm, 'freq_bins', 'Frequency modulation');

%% functions

% function plot_binned_epoch_by_cell(feat, field_name, ttl)
%     nexttile; hold on;
%     col_wt = [0 0 0];
%     col_ko = [144 0 0] / 255;
% 
%     M_wt = get_binned_matrix(feat, field_name, 'WT');  % cells x bins
%     M_ko = get_binned_matrix(feat, field_name, 'KO');
% 
%     if ~isempty(M_wt)
%         n_bins = size(M_wt, 2);
%     else
%         n_bins = size(M_ko, 2);
%     end
%     x = 1:n_bins;
% 
%     if ~isempty(M_wt)
%         errorbar(x, mean(M_wt, 1, 'omitnan'), ...
%             std(M_wt, 0, 1, 'omitnan') ./ sqrt(size(M_wt, 1)), ...
%             'Color', col_wt, 'LineWidth', 2, 'CapSize', 6);
%     end
%     if ~isempty(M_ko)
%         errorbar(x, mean(M_ko, 1, 'omitnan'), ...
%             std(M_ko, 0, 1, 'omitnan') ./ sqrt(size(M_ko, 1)), ...
%             'Color', col_ko, 'LineWidth', 2, 'CapSize', 6);
%     end
% 
%     xlabel('Bin');
%     ylabel('Norm. activity (per cell)');
%     title(ttl);
%     legend('WT', 'KO', 'Location', 'best');
%     legend('boxoff');
%     set(gca, 'Color', 'w', 'XGrid', 'off', 'YGrid', 'off', ...
%         'XMinorGrid', 'off', 'YMinorGrid', 'off');
%     style_offset_axes();
% end

function style_axes()
    ax = gca;
    ax.FontSize = 20;
    ax.Box = 'off';
    ax.LineWidth = 2;
end

function style_offset_axes()
    ax = gca;
    ax.FontSize = 20;
    ax.Box = 'off';
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.TickLength = [0.02 0.02];
    xl = xlim(ax);
    yl = ylim(ax);
    pad_x = 0.08 * max(diff(xl), eps);
    pad_y = 0.08 * max(diff(yl), eps);
    xlim(ax, [xl(1) - pad_x, xl(2)]);
    ylim(ax, [yl(1) - pad_y, yl(2)]);
    drawnow;
    try
        ax.XRuler.Axle.VertexData(1, 1) = min(ax.XTick);
        ax.XRuler.Axle.VertexData(1, 2) = max(ax.XTick);
        ax.YRuler.Axle.VertexData(2, 1) = min(ax.YTick);
        ax.YRuler.Axle.VertexData(2, 2) = max(ax.YTick);
    catch
    end
end

function data = add_retina_id_if_missing(data)
    for i = 1:numel(data)
        if ~isfield(data(i), 'retina_id') || isempty(data(i).retina_id)
            if isfield(data(i), 'mouse_id') && isfield(data(i), 'retina_left_right') ...
                    && ~isempty(data(i).mouse_id) && ~isempty(data(i).retina_left_right)
                data(i).retina_id = strcat(string(data(i).mouse_id), "_", string(data(i).retina_left_right));
            elseif isfield(data(i), 'rec_id') && ~isempty(data(i).rec_id)
                data(i).retina_id = string(data(i).rec_id);  % fallback
            else
                data(i).retina_id = "unknown";
            end
        end
    end
end

function plot_chirp_means_per_retina(data, chirp_mat, cell_idx, base_color, fade_step)
    if isempty(cell_idx), return; end

    retina_ids = string({data(cell_idx).retina_id});
    [u_ret, ~, ic] = unique(retina_ids, 'stable');
    n_ret = numel(u_ret);
    
    for r = 1:n_ret
        idx_this_retina = cell_idx(ic == r);
        if isempty(idx_this_retina), continue; end
        if numel(idx_this_retina) < 5, continue; end
        mean_trace = mean(chirp_mat(idx_this_retina, :), 1);

        % fade lines within genotype so you can see individual retinas
        c = base_color * (1 - fade_step * (r-1) / max(n_ret-1, 1));
        plot(mean_trace, 'Color', c, 'LineWidth', 1.5);

        % optional: print labels in command window
        fprintf('  %s: %d cells\n', u_ret(r), numel(idx_this_retina));
    end
end


% function for shifting chirp response
function y = shift_chirp_trace(x, lag)
    % lag > 0: shift trace to the right (later)
    % lag < 0: shift trace to the left (earlier)
    x = x(:)';
    n = numel(x);
    y = nan(1, n);

    if lag > 0
        y(1+lag:n) = x(1:n-lag);
    elseif lag < 0
        y(1:n+lag) = x(1-lag:n);
    else
        y = x;
    end
end


function feat = quantify_chirp_features(data, chirp_mat, cell_idx, epochs, n_amp_bins, n_freq_bins, genotype_label)
    n = numel(cell_idx);
    feat = struct();

    feat.cell_idx   = cell_idx(:);
    feat.genotype   = repmat(string(genotype_label), n, 1);
    feat.retina_id  = string({data(cell_idx).retina_id})';
    feat.peak_ON1   = nan(n,1);
    feat.peak_ON2   = nan(n,1);
    feat.amp_bins   = nan(n, n_amp_bins);
    feat.freq_bins  = nan(n, n_freq_bins);

    for k = 1:n
        i = cell_idx(k);
        tr = chirp_mat(i,:);

        % peaks: 95th percentile in response window (as in figure_chirp_DS_cells)
        feat.peak_ON1(k) = prctile(tr(epochs.ON1), 95);
        feat.peak_ON2(k) = prctile(tr(epochs.ON2), 95);

        % binned means in amplitude / frequency sections
        feat.amp_bins(k,:)  = bin_trace_mean(tr, epochs.amp,  n_amp_bins);
        feat.freq_bins(k,:) = bin_trace_mean(tr, epochs.freq, n_freq_bins);
    end
end

function b = bin_trace_mean(trace, frame_idx, n_bins)
    seg = trace(frame_idx);
    edges = round(linspace(1, numel(seg)+1, n_bins+1));
    b = nan(1, n_bins);
    for bb = 1:n_bins
        idx = edges(bb):(edges(bb+1)-1);
        b(bb) = mean(seg(idx), 'omitnan');
    end
end

function plot_peak_box_with_retina_scatter(feat, field_name, ttl)
    nexttile; hold on;

    col_wt_base = [0 0 0];           % #000000
    col_ko_base = [144 0 0] / 255;   % #900000
    alpha_pt = 0.55;

    [y_wt, ret_wt] = get_peak_data(feat, field_name, 'WT');
    [y_ko, ret_ko] = get_peak_data(feat, field_name, 'KO');

    if isempty(y_wt) && isempty(y_ko)
        title([ttl ' (no data)']);
        style_axes();
        return;
    end

    % --- boxplots (genotype colors) ---
    if ~isempty(y_wt)
        boxplot(y_wt, 'Positions', 1, 'Colors', col_wt_base, 'Symbol', '', 'Widths', 0.45);
    end
    if ~isempty(y_ko)
        boxplot(y_ko, 'Positions', 2, 'Colors', col_ko_base, 'Symbol', '', 'Widths', 0.45);
    end
    set(gca, 'XTick', [1 2], 'XTickLabel', {'WT', 'KO'});

    % --- retina color maps within each genotype ---
    [ret_wt_u, col_wt_ret] = retina_colors(ret_wt, col_wt_base);
    [ret_ko_u, col_ko_ret] = retina_colors(ret_ko, col_ko_base);

    jit = 0.08;

    for ii = 1:numel(y_wt)
        r = find(ret_wt_u == ret_wt(ii), 1);
        scatter(1 + jit*randn, y_wt(ii), 40, col_wt_ret(r,:), 'filled', ...
            'MarkerFaceAlpha', alpha_pt, 'MarkerEdgeColor', 'none');
    end

    for ii = 1:numel(y_ko)
        r = find(ret_ko_u == ret_ko(ii), 1);
        scatter(2 + jit*randn, y_ko(ii), 40, col_ko_ret(r,:), 'filled', ...
            'MarkerFaceAlpha', alpha_pt, 'MarkerEdgeColor', 'none');
    end

    ylabel('Response');
    title(ttl);

    % --- legend: one entry per retina ---
    hold on;
    h_leg = gobjects(0);
    leg_txt = {};

    for r = 1:numel(ret_wt_u)
        h_leg(end+1) = scatter(nan, nan, 45, col_wt_ret(r,:), 'filled', ...
            'MarkerFaceAlpha', alpha_pt); %#ok<AGROW>
        leg_txt{end+1} = sprintf('WT: %s', ret_wt_u(r)); %#ok<AGROW>
    end
    for r = 1:numel(ret_ko_u)
        h_leg(end+1) = scatter(nan, nan, 45, col_ko_ret(r,:), 'filled', ...
            'MarkerFaceAlpha', alpha_pt); %#ok<AGROW>
        leg_txt{end+1} = sprintf('KO: %s', ret_ko_u(r)); %#ok<AGROW>
    end

    if ~isempty(h_leg)
        legend(h_leg, leg_txt, 'Location', 'eastoutside', 'FontSize', 8);
    end
    style_axes();
end

function [ret_unique, cols] = retina_colors(ret_ids, base_col)
    ret_unique = unique(ret_ids, 'stable');
    n = numel(ret_unique);
    cols = nan(n, 3);

    % lighter -> darker shades of the same base color
    % WT: gray -> black ; KO: light red -> #900000
    for r = 1:n
        frac = 0.35 + 0.65 * (r / max(n, 1));   % 35% to 100% intensity
        cols(r,:) = base_col * frac;

        % for WT only, add a little gray so shades are visible on white bg
        if isequal(base_col, [0 0 0]) && n > 1
            cols(r,:) = cols(r,:) * (1 - 0.15*(r-1)/(n-1)) + 0.15*(1 - (r-1)/(n-1));
        end
    end
end

function [y, ret_id] = get_peak_data(feat, field_name, geno)
    y = [];
    ret_id = string.empty(0,1);
    for i = 1:numel(feat)
        if all(string(feat(i).genotype) == geno)
            y = feat(i).(field_name)(:);
            ret_id = string(feat(i).retina_id(:));
            return;
        end
    end
end

function plot_binned_epoch_by_retina(feat, field_name, ttl)
    nexttile; hold on;
    col_wt = [0 0 0];
    col_ko = [144 0 0] / 255;   % #900000

    Mret_wt = get_binned_matrix_per_retina(feat, field_name, 'WT');
    Mret_ko = get_binned_matrix_per_retina(feat, field_name, 'KO');

    if isempty(Mret_wt) && isempty(Mret_ko)
        title([ttl ' (no data)']);
        set(gca, 'Color', 'w', 'XGrid', 'off', 'YGrid', 'off', ...
            'XMinorGrid', 'off', 'YMinorGrid', 'off');
        style_offset_axes();
        return;
    end

    if ~isempty(Mret_wt)
        n_bins = size(Mret_wt, 2);
    else
        n_bins = size(Mret_ko, 2);
    end
    x = 1:n_bins;

    if ~isempty(Mret_wt)
        m_wt  = mean(Mret_wt, 1, 'omitnan');
        sem_wt = std(Mret_wt, 0, 1, 'omitnan') ./ sqrt(size(Mret_wt, 1));
        errorbar(x, m_wt, sem_wt, 'Color', col_wt, 'LineWidth', 2, 'CapSize', 6);
    end
    if ~isempty(Mret_ko)
        m_ko  = mean(Mret_ko, 1, 'omitnan');
        sem_ko = std(Mret_ko, 0, 1, 'omitnan') ./ sqrt(size(Mret_ko, 1));
        errorbar(x, m_ko, sem_ko, 'Color', col_ko, 'LineWidth', 2, 'CapSize', 6);
    end

    xlabel('Bin');
    ylabel('Norm. activity (per retina)');
    title(ttl);
    legend('WT', 'KO', 'Location', 'best');
    legend('boxoff');
    set(gca, 'Color', 'w', 'XGrid', 'off', 'YGrid', 'off', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off');
    style_offset_axes();
end

function Mret = get_binned_matrix_per_retina(feat, field_name, geno)
    Mret = [];
    for i = 1:numel(feat)
        if ~all(string(feat(i).genotype) == geno), continue; end

        M   = feat(i).(field_name);              % neurons x bins
        ret = string(feat(i).retina_id(:));
        u_ret = unique(ret, 'stable');

        Mret = nan(numel(u_ret), size(M, 2));
        for r = 1:numel(u_ret)
            Mret(r, :) = mean(M(ret == u_ret(r), :), 1, 'omitnan');
        end
        return;
    end
end
function M = get_binned_matrix(feat, field_name, geno)
    M = [];
    for i = 1:numel(feat)
        if all(string(feat(i).genotype) == geno)
            M = feat(i).(field_name);   % neurons x bins
            return;
        end
    end
end

function plot_retina_bin_scatter(feat, field_name, geno, x)
    f = feat(strcmp({feat.genotype}, geno));
    if isempty(f), return; end

    retinas = unique([f.retina_id], 'stable');
    cmap = lines(numel(retinas));

    for r = 1:numel(retinas)
        idx = strcmp({f.retina_id}, retinas(r));
        M = vertcat(f(idx).(field_name));
        m_ret = mean(M, 1, 'omitnan');
        scatter(x, m_ret, 45, cmap(r,:), 'filled', 'MarkerFaceAlpha', 0.8);
    end
end

function add_epoch_patch(fr, yL, col)
    patch([fr(1) fr(end) fr(end) fr(1)], [yL(1) yL(1) yL(2) yL(2)], ...
        col, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
end


function plot_peak_by_retina(feat, field_name, ttl)
    nexttile; hold on;

    col_wt = [0 0 0];
    col_ko = [144 0 0] / 255;
    alpha_pt = 0.8;

    [y_wt, ret_wt] = get_peak_data(feat, field_name, 'WT');
    [y_ko, ret_ko] = get_peak_data(feat, field_name, 'KO');

    ret_wt_u = unique(ret_wt, 'stable');
    ret_ko_u = unique(ret_ko, 'stable');

    m_wt = arrayfun(@(r) mean(y_wt(ret_wt == r), 'omitnan'), ret_wt_u);
    m_ko = arrayfun(@(r) mean(y_ko(ret_ko == r), 'omitnan'), ret_ko_u);

    % boxplot on retina-level means
    if ~isempty(m_wt) && ~isempty(m_ko)
        boxplot([m_wt(:); m_ko(:)], [ones(numel(m_wt),1); 2*ones(numel(m_ko),1)], ...
            'Colors', 'k', 'Symbol', '', 'Widths', 0.45);
    end
    set(gca, 'XTick', [1 2], 'XTickLabel', {'WT', 'KO'});

    % one point per retina
    [~, col_wt_ret] = retina_colors(ret_wt_u, col_wt);
    [~, col_ko_ret] = retina_colors(ret_ko_u, col_ko);

    for r = 1:numel(m_wt)
        scatter(1 + 0.06*randn, m_wt(r), 70, col_wt_ret(r,:), 'filled', ...
            'MarkerFaceAlpha', alpha_pt, 'DisplayName', char(ret_wt_u(r)));
    end
    for r = 1:numel(m_ko)
        scatter(2 + 0.06*randn, m_ko(r), 70, col_ko_ret(r,:), 'filled', ...
            'MarkerFaceAlpha', alpha_pt, 'DisplayName', char(ret_ko_u(r)));
    end

    ylabel('Per-retina mean'); title([ttl ' (retina means)']);
    legend('Location', 'eastoutside', 'FontSize', 8);
    style_axes();
end

function stats = compare_retinas_wt_ko(feat, field_name, summary_type)
    % summary_type: 'scalar' (peaks), 'mean', 'max', or 'auc' (for amp_bins/freq_bins)
    if nargin < 3 || isempty(summary_type)
        summary_type = 'scalar';
    end

    [m_wt, ret_wt_u] = get_retina_summary(feat, field_name, 'WT', summary_type);
    [m_ko, ret_ko_u] = get_retina_summary(feat, field_name, 'KO', summary_type);

    stats = struct();
    stats.field = field_name;
    stats.summary = summary_type;
    stats.m_wt = m_wt(:);
    stats.m_ko = m_ko(:);
    stats.ret_wt = ret_wt_u;
    stats.ret_ko = ret_ko_u;
    stats.n_wt = numel(m_wt);
    stats.n_ko = numel(m_ko);

    if stats.n_wt < 2 || stats.n_ko < 2
        stats.p = NaN;
        stats.h = NaN;
        stats.test = 'ranksum (insufficient retinas)';
        return;
    end

    [stats.p, stats.h] = ranksum(m_wt, m_ko);   % two-sided Mann-Whitney
    stats.test = 'Wilcoxon rank-sum (ranksum)';
    stats.median_wt = median(m_wt, 'omitnan');
    stats.median_ko = median(m_ko, 'omitnan');
end

function [m_ret, ret_u] = get_retina_summary(feat, field_name, geno, summary_type)
    [y, ret] = get_peak_data(feat, field_name, geno);
    ret_u = unique(ret, 'stable');
    m_ret = nan(numel(ret_u), 1);

    for r = 1:numel(ret_u)
        idx = (ret == ret_u(r));
        if strcmp(summary_type, 'scalar')
            m_ret(r) = mean(y(idx), 'omitnan');
        else
            M = get_binned_matrix(feat, field_name, geno);
            Mret = mean(M(ret == ret_u(r), :), 1, 'omitnan');  % 1 x n_bins
            switch summary_type
                case 'mean'
                    m_ret(r) = mean(Mret, 'omitnan');
                case 'max'
                    m_ret(r) = max(Mret, [], 'omitnan');
                case 'auc'
                    m_ret(r) = trapz(Mret);
                otherwise
                    error('Unknown summary_type: %s', summary_type);
            end
        end
    end
end

function print_chirp_stat(stats, label)
    fprintf('%s | WT n=%d, KO n=%d | median WT=%.4f, KO=%.4f | p=%.4f', ...
        label, stats.n_wt, stats.n_ko, stats.median_wt, stats.median_ko, stats.p);
    if stats.p < 0.05
        fprintf(' *\n');
    else
        fprintf('\n');
    end
end


function results = compare_bins_with_fdr(feat, field_name, label, replicate)
    % replicate: 'retina' (default) or 'cell'
    if nargin < 4 || isempty(replicate)
        replicate = 'retina';
    end
    use_cells = strcmpi(replicate, 'cell');

    if use_cells
        M_wt = get_binned_matrix(feat, field_name, 'WT');
        M_ko = get_binned_matrix(feat, field_name, 'KO');
        unit_name = 'cells';
    else
        M_wt = get_binned_matrix_per_retina(feat, field_name, 'WT');
        M_ko = get_binned_matrix_per_retina(feat, field_name, 'KO');
        unit_name = 'retinas';
    end

    if isempty(M_wt) || isempty(M_ko)
        error('No %s data for %s', unit_name, field_name);
    end

    n_bins = size(M_wt, 2);
    p = nan(1, n_bins);
    h_raw = false(1, n_bins);
    median_wt = nan(1, n_bins);
    median_ko = nan(1, n_bins);

    for b = 1:n_bins
        x_wt = M_wt(:, b); x_wt = x_wt(isfinite(x_wt));
        x_ko = M_ko(:, b); x_ko = x_ko(isfinite(x_ko));
        median_wt(b) = median(x_wt, 'omitnan');
        median_ko(b) = median(x_ko, 'omitnan');

        if numel(x_wt) >= 2 && numel(x_ko) >= 2
            [p(b), h_raw(b)] = ranksum(x_wt, x_ko);
        else
            p(b) = NaN;
            h_raw(b) = false;
        end
    end

    q = fdr_bh(p);                         % FDR within this epoch
    sig_fdr = q < 0.05;

    results = table((1:n_bins)', p', q', sig_fdr', median_wt', median_ko', ...
        'VariableNames', {'bin', 'p', 'q_FDR', 'sig_FDR', 'median_WT', 'median_KO'});
    results.epoch = repmat(string(label), n_bins, 1);
    if use_cells
        results.n_WT_cells = repmat(size(M_wt, 1), n_bins, 1);
        results.n_KO_cells = repmat(size(M_ko, 1), n_bins, 1);
    else
        results.n_WT_retinas = repmat(size(M_wt, 1), n_bins, 1);
        results.n_KO_retinas = repmat(size(M_ko, 1), n_bins, 1);
    end

    fprintf('\n=== %s modulation: per-bin ranksum + FDR (%s) ===\n', label, unit_name);
    fprintf('WT %s = %d, KO %s = %d\n', unit_name, size(M_wt,1), unit_name, size(M_ko,1));
    for b = 1:n_bins
        star = '';
        if sig_fdr(b), star = ' *'; end
        fprintf('  bin %2d: p=%.4g, q=%.4g, median WT=%.4f, KO=%.4f%s\n', ...
            b, p(b), q(b), median_wt(b), median_ko(b), star);
    end

    % --- plots ---
    figure('Name', sprintf('%s bins: p and FDR (%s)', label, unit_name));
    tiledlayout(2,1);

    nexttile; hold on;
    bar(1:n_bins, p, 'FaceColor', [0.7 0.7 0.7]);
    yline(0.05, 'r--', 'p=0.05');
    xlabel('Bin (1=early epoch, higher=late)'); ylabel('p-value');
    title(sprintf('%s: uncorrected p per bin (%s)', label, unit_name));
    style_axes();

    nexttile; hold on;
    bar(1:n_bins, q, 'FaceColor', [0.4 0.4 0.8]);
    yline(0.05, 'r--', 'FDR=0.05');
    xlabel('Bin'); ylabel('q (FDR)');
    title(sprintf('%s: Benjamini-Hochberg FDR per bin (%s)', label, unit_name));
    style_axes();

    % mark significant bins on modulation curves
    annotate_sig_bins_on_curve(feat, field_name, label, sig_fdr, replicate);
end

function q = fdr_bh(p)
    % Benjamini-Hochberg FDR; works for row or column input
    sz = size(p);
    p = p(:);                    % force column
    q = nan(size(p));
    valid = ~isnan(p);
    pv = p(valid);
    m = numel(pv);

    if m == 0
        q = reshape(q, sz);
        return;
    end

    [psorted, ord] = sort(pv);   % both m x 1
    ranks = (1:m)';

    qtemp = psorted .* m ./ ranks;

    % monotonicity (step-up)
    for i = m-1:-1:1
        qtemp(i) = min(qtemp(i), qtemp(i+1));
    end
    qtemp = min(qtemp, 1);

    qv = nan(m, 1);
    qv(ord) = qtemp(:);          % same orientation
    q(valid) = qv;

    q = reshape(q, sz);          % restore row if p was row
end

function annotate_sig_bins_on_curve(feat, field_name, label, sig_fdr, replicate)
    if nargin < 5 || isempty(replicate)
        replicate = 'retina';
    end
    use_cells = strcmpi(replicate, 'cell');
    if use_cells
        M_wt = get_binned_matrix(feat, field_name, 'WT');
        M_ko = get_binned_matrix(feat, field_name, 'KO');
        ylab = 'Mean response (per cell)';
        unit_name = 'cells';
    else
        M_wt = get_binned_matrix_per_retina(feat, field_name, 'WT');
        M_ko = get_binned_matrix_per_retina(feat, field_name, 'KO');
        ylab = 'Mean response (per retina)';
        unit_name = 'retinas';
    end
    x = 1:size(M_wt, 2);

    figure('Name', sprintf('%s mean curves + FDR sig bins (%s)', label, unit_name)); hold on;
    errorbar(x, mean(M_wt,1,'omitnan'), std(M_wt,0,1,'omitnan')./sqrt(size(M_wt,1)), ...
        'k', 'LineWidth', 2, 'CapSize', 6);
    errorbar(x, mean(M_ko,1,'omitnan'), std(M_ko,0,1,'omitnan')./sqrt(size(M_ko,1)), ...
        'Color', [144 0 0]/255, 'LineWidth', 2, 'CapSize', 6);

    yl = ylim;
    for b = find(sig_fdr)
        patch([b-0.4 b+0.4 b+0.4 b-0.4], [yl(1) yl(1) yl(2) yl(2)], ...
            [1 0.9 0.3], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    end

    xlabel('Bin'); ylabel(ylab);
    title(sprintf('%s: yellow = FDR q<0.05 (%s)', label, unit_name));
    legend('WT', 'KO');
    style_axes();
end

function results_all = combine_bin_results(results_freq, results_amp)
    results_all = [results_freq; results_amp];
end


function [idx_keep, info] = filter_cells_by_retina_count(data, cell_idx, min_n)
    if isempty(cell_idx)
        idx_keep = [];
        info = table();
        return;
    end

    ret_ids = string({data(cell_idx).retina_id})';
    u_ret = unique(ret_ids, 'stable');

    n_cells = zeros(numel(u_ret), 1);
    for r = 1:numel(u_ret)
        n_cells(r) = sum(ret_ids == u_ret(r));
    end

    keep_ret = n_cells >= min_n;
    ret_keep = u_ret(keep_ret);
    ret_drop = u_ret(~keep_ret);

    keep_mask = ismember(ret_ids, ret_keep);
    idx_keep = cell_idx(keep_mask);

    info = table(u_ret, n_cells, keep_ret, ...
        'VariableNames', {'retina_id', 'n_cells', 'included'});

    fprintf('  kept %d/%d retinas, %d/%d cells\n', ...
        sum(keep_ret), numel(u_ret), numel(idx_keep), numel(cell_idx));
    if ~isempty(ret_drop)
        fprintf('  excluded retinas (< %d cells): %s\n', min_n, strjoin(ret_drop, ', '));
    end
end

function Mret = get_chirp_matrix_per_retina(data, chirp_mat, cell_idx, min_cells_per_retina)
    if nargin < 4, min_cells_per_retina = 1; end
    if isempty(cell_idx)
        Mret = [];
        return;
    end

    ret_ids = string({data(cell_idx).retina_id})';
    u_ret = unique(ret_ids, 'stable');
    n_frames = size(chirp_mat, 2);

    rows = {};
    for r = 1:numel(u_ret)
        idx_r = cell_idx(ret_ids == u_ret(r));
        if numel(idx_r) < min_cells_per_retina, continue; end
        rows{end+1} = mean(chirp_mat(idx_r, :), 1, 'omitnan'); %#ok<AGROW>
    end

    if isempty(rows)
        Mret = [];
    else
        Mret = vertcat(rows{:});   % retinas x frames
    end
end


% Stats 

function results = compare_bins_lme(feat, field_name, label)
    M_wt = get_binned_matrix(feat, field_name, 'WT');
    M_ko = get_binned_matrix(feat, field_name, 'KO');
    [~, ret_wt] = get_peak_data(feat, 'peak_ON1', 'WT');
    [~, ret_ko] = get_peak_data(feat, 'peak_ON1', 'KO');

    n_bins = size(M_wt, 2);
    p = nan(1, n_bins);
    estimate = nan(1, n_bins);
    df2 = nan(1, n_bins);
    for b = 1:n_bins
        lme = fit_geno_lme(M_wt(:,b), M_ko(:,b), ret_wt, ret_ko);
        [p(b), estimate(b), ~, df2(b)] = lme_geno_p(lme);
    end
    q = fdr_bh(p);
    results = table((1:n_bins)', p', q', estimate', df2', ...
        'VariableNames', {'bin', 'p', 'q_FDR', 'WT_minus_ref', 'DF2_Satterthwaite'});
    results.epoch = repmat(string(label), n_bins, 1);

    fprintf('\n=== %s modulation: LME y ~ Genotype + (1|Retina), Satterthwaite + FDR ===\n', label);
    fprintf('WT cells = %d, KO cells = %d\n', size(M_wt,1), size(M_ko,1));
    for b = 1:n_bins
        star = '';
        if q(b) < 0.05, star = ' *'; end
        fprintf('  bin %2d: estimate=%.4f, DF2=%.2f, p=%.4g, q=%.4g%s\n', ...
            b, estimate(b), df2(b), p(b), q(b), star);
    end
end

function lme = fit_geno_lme(y_wt, y_ko, ret_wt, ret_ko)
    y = [y_wt(:); y_ko(:)];
    geno = [repmat({'WT'}, numel(y_wt), 1); repmat({'KO'}, numel(y_ko), 1)];
    ret  = [ret_wt(:); ret_ko(:)];
    % prefix genotype so WT/KO retina IDs cannot collide
    ret_id = strcat(string(geno), "_", string(ret));
    ok = isfinite(y);
    tbl = table(y(ok), categorical(geno(ok)), categorical(ret_id(ok)), ...
        'VariableNames', {'y', 'Genotype', 'Retina'});
    lme = fitlme(tbl, 'y ~ Genotype + (1|Retina)', 'FitMethod', 'REML');
end

function [p, estimate, name, df2] = lme_geno_p(lme)
    names = string(lme.Coefficients.Name);
    i = find(startsWith(names, 'Genotype_'), 1);
    estimate = NaN;
    name = "";
    if ~isempty(i)
        estimate = lme.Coefficients.Estimate(i);
        name = names(i);
    end
    p = NaN;
    df2 = NaN;
    try
        an = anova(lme, 'DFMethod', 'satterthwaite');
        terms = an.Term;
        if iscell(terms)
            terms = terms(:);
        else
            terms = cellstr(string(terms));
        end
        terms = strtrim(terms);
        ig = find(strcmp(terms, 'Genotype'), 1);
        if isempty(ig)
            error('No Genotype term in ANOVA table.');
        end
        p = double(an.pValue(ig));
        df2 = double(an.DF2(ig));
    catch ME
        warning('Satterthwaite ANOVA parse failed (%s); using residual-DF p.', ME.message);
        if ~isempty(i)
            p = lme.Coefficients.pValue(i);
            df2 = lme.Coefficients.DF(i);
        end
    end
end

function print_lme_geno(lme, label)
    [p, estimate, name, df2] = lme_geno_p(lme);
    fprintf('\n%s\n', label);
    disp(lme);
    try
        disp(anova(lme, 'DFMethod', 'satterthwaite'));
    catch
    end
    fprintf('  contrast %s = %.4f | Satterthwaite DF2=%.2f | p=%.4g\n', ...
        name, estimate, df2, p);
end