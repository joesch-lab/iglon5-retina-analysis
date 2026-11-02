% load data
clear;
wt = load('<DATA_ROOT>/SACs_data/wt_rf_grouped_data.mat').sacs_data;
ko = load('<DATA_ROOT>/SACs_data/ko_rf_grouped_data.mat').sacs_data;


%% Select based on noise 
% idx cells above dB >15 - good SNR as in Gupta 2023, Nature Neurosci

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

% Average spatial RF based on SNR-selected cells
[spatial_wt_stack, spatial_ko_stack] = show_average_SACs_RF(wt,ko,idx_wt_SNR,idx_ko_SNR,is_ON_wt,is_ON_ko);


%% Data split by FOV
show_average_SACs_RF_by_FOV(wt,idx_wt_SNR, is_ON_wt)

show_average_SACs_RF_by_FOV(ko,idx_ko_SNR, is_ON_ko)


%%
% DEPRECATED analysis
% %% compute profile along x axis and get average per fov
% 
% % For each recording, collapse the 2D RF along the y-dimension to obtain
% % a 1D profile along the x-axis, then average profiles across FOVs.
% 
% % WT: x-axis profiles per recording
% x_profiles_wt = cell(numel(unique_rec_wt), 1);
% for rr = 1:numel(unique_rec_wt)
%     this_rf = avg_spatial_wt_byrec{rr};
%     if isempty(this_rf)
%         x_profiles_wt{rr} = [];
%         continue;
%     end
%     % average over rows (y) to get profile along x
%     x_profiles_wt{rr} = squeeze(mean(this_rf, 1));
% end
% 
% % KO: x-axis profiles per recording
% x_profiles_ko = cell(numel(unique_rec_ko), 1);
% for rr = 1:numel(unique_rec_ko)
%     this_rf = avg_spatial_ko_byrec{rr};
%     if isempty(this_rf)
%         x_profiles_ko{rr} = [];
%         continue;
%     end
%     % average over rows (y) to get profile along x
%     x_profiles_ko{rr} = squeeze(mean(this_rf, 1));
% end
% 
% % Convert to matrices (FOV x x-position), skipping empty entries
% valid_wt = ~cellfun(@isempty, x_profiles_wt);
% valid_ko = ~cellfun(@isempty, x_profiles_ko);
% 
% wt_prof_mat = [];
% ko_prof_mat = [];
% 
% if any(valid_wt)
%     wt_prof_mat = cat(1, x_profiles_wt{valid_wt});
% end
% 
% if any(valid_ko)
%     ko_prof_mat = cat(1, x_profiles_ko{valid_ko});
% end
% 
% % Grand-average profile across FOVs
% mean_wt_profile = [];
% mean_ko_profile = [];
% 
% if ~isempty(wt_prof_mat)
%     mean_wt_profile = mean(wt_prof_mat, 1);
% end
% 
% if ~isempty(ko_prof_mat)
%     mean_ko_profile = mean(ko_prof_mat, 1);
% end
% 
% % Plot per-FOV profiles and grand mean for WT and KO
% figure;
% tiledlayout(2,1);
% 
% % WT
% nexttile; hold on;
% if ~isempty(wt_prof_mat)
%     plot(wt_prof_mat', 'Color', [0.7 0.7 1]);     % individual FOVs
%     plot(mean_wt_profile, 'k', 'LineWidth', 2);   % grand mean
% end
% xlabel('x ');
% ylabel('Response');
% title('WT RF x-profile per FOV');
% box off;
% 
% % KO
% nexttile; hold on;
% if ~isempty(ko_prof_mat)
%     plot(ko_prof_mat', 'Color', [1 0.7 0.7]);     % individual FOVs
%     plot(mean_ko_profile, 'r', 'LineWidth', 2);   % grand mean
% end
% xlabel('x)');
% ylabel('Response');
% title('KO RF x-profile per FOV');
% box off;


%% Compare centre sizes with gaus fit

% assume 10 um / pixel as in other RF analyses
pixelSize_mm  = 10 / 1000;
pixelArea_mm2 = pixelSize_mm^2;

% WT: center sizes for ON and OFF cells separately
wt_centre_ON  = [];
wt_centre_OFF = [];
for ii = 1:numel(idx_wt_SNR)
    i = idx_wt_SNR(ii);
    g = wt(i).gaussian_props;
    if isstruct(g) && isfield(g, 'center_mask') && ~isempty(g.center_mask)
        mask = g.center_mask;
        area_mm2 = sum(mask(:)) * pixelArea_mm2;
        if is_ON_wt(ii)
            wt_centre_ON(end+1) = area_mm2;
        else
            wt_centre_OFF(end+1) = area_mm2;
        end
    end
end

% KO: center sizes for ON and OFF cells separately
ko_centre_ON  = [];
ko_centre_OFF = [];
for ii = 1:numel(idx_ko_SNR)
    i = idx_ko_SNR(ii);
    g = ko(i).gaussian_props;
    if isstruct(g) && isfield(g, 'center_mask') && ~isempty(g.center_mask)
        mask = g.center_mask;
        area_mm2 = sum(mask(:)) * pixelArea_mm2;
        if is_ON_ko(ii)
            ko_centre_ON(end+1) = area_mm2;
        else
            ko_centre_OFF(end+1) = area_mm2;
        end
    end
end
%%
% --- build cell-level table for ON SACs (FOV = recording) ---
tbl_on = table([], [], [], 'VariableNames', {'CenterSize', 'Genotype', 'FOV_id'});
for ii = 1:numel(idx_wt_SNR)
    i = idx_wt_SNR(ii);
    if ~is_ON_wt(ii), continue; end
    g = wt(i).gaussian_props;
    if ~isstruct(g) || ~isfield(g, 'center_mask') || isempty(g.center_mask), continue; end
    area_mm2 = sum(g.center_mask(:)) * pixelArea_mm2;
    fov_id = get_fov_id(wt(i), 'WT');
    tbl_on = [tbl_on; {area_mm2, 'WT', fov_id}]; %#ok<AGROW>
end
for ii = 1:numel(idx_ko_SNR)
    i = idx_ko_SNR(ii);
    if ~is_ON_ko(ii), continue; end
    g = ko(i).gaussian_props;
    if ~isstruct(g) || ~isfield(g, 'center_mask') || isempty(g.center_mask), continue; end
    area_mm2 = sum(g.center_mask(:)) * pixelArea_mm2;
    fov_id = get_fov_id(ko(i), 'KO');
    tbl_on = [tbl_on; {area_mm2, 'KO', fov_id}]; %#ok<AGROW>
end
% keep WT as reference level
tbl_on.Genotype = categorical(tbl_on.Genotype, {'WT', 'KO'});
tbl_on.FOV_id = categorical(tbl_on.FOV_id);
fprintf('\n=== ON SAC centre size LMM (FOV random effect) ===\n');
fprintf('WT: %d cells, %d FOVs\n', ...
    sum(tbl_on.Genotype == 'WT'), numel(unique(tbl_on.FOV_id(tbl_on.Genotype == 'WT'))));
fprintf('KO: %d cells, %d FOVs\n', ...
    sum(tbl_on.Genotype == 'KO'), numel(unique(tbl_on.FOV_id(tbl_on.Genotype == 'KO'))));
% linear mixed-effects model
lme_cent_ON = fitlme(tbl_on, 'CenterSize ~ Genotype + (1|FOV_id)', 'FitMethod', 'REML');
disp(lme_cent_ON);
anova(lme_cent_ON);   % F-test for Genotype
% genotype coefficient = KO - WT (mm^2), if WT is reference
coefTbl = lme_cent_ON.Coefficients;
disp(coefTbl);
% optional: log-transform if distribution is very skewed
tbl_on.logCenterSize = log(tbl_on.CenterSize);
lme_cent_ON_log = fitlme(tbl_on, 'logCenterSize ~ Genotype + (1|FOV_id)', 'FitMethod', 'REML');
disp('--- log(center size) model ---');
disp(lme_cent_ON_log);
anova(lme_cent_ON_log);

%%
% simple comparison histograms: ON and OFF separately
figure;
subplot(1,2,1);
plot_histogram_comparison(wt_centre_ON, ko_centre_ON, [], 'SAC centre size ON (mm^2)', 0.01);

subplot(1,2,2);
plot_histogram_comparison(wt_centre_OFF, ko_centre_OFF, [], 'SAC centre size OFF (mm^2)', 0.01);


%% Plot mask on every neuron SACs RF for WT and KO in separate figures


% plot_SACs_RF_with_center_mask(wt, idx_wt_SNR, is_ON_wt, 'WT SACs');
% plot_SACs_RF_with_center_mask(ko, idx_ko_SNR, is_ON_ko, 'KO SACs');
% 



%% Do radial average of RFs for every neuron


radius = 40; % pixel
dr = 1; % radial bin width in pix

% ON cells
[radial_profile_wt_ON, r_centers_wt] = compute_radial_profile_rf (spatial_wt_stack(:,:,is_ON_wt), radius, dr);
[radial_profile_ko_ON, r_centers_ko] = compute_radial_profile_rf (spatial_ko_stack(:,:,is_ON_ko), radius, dr);


% Plot per-FOV radial profiles and grand mean for WT and KO
figure;
tiledlayout(2,1);

% WT
nexttile; hold on;
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;
%ax.YScale = 'log'; 

plot(radial_profile_wt_ON', 'Color', [0.7 0.7 0.7]);     % individual FOVs
plot(mean(radial_profile_wt_ON,1), 'k', 'LineWidth', 2);   % grand mean
xlabel('x ');
ylabel('Response');
ylim([-0.5, 1])
title('WT RF radial profile per neuron');




% KO
nexttile; hold on;
plot(radial_profile_ko_ON', 'Color', [1 0.7 0.7]);     % individual FOVs
plot(mean(radial_profile_ko_ON)', 'Color','#900000', 'LineWidth', 2);   % grand mean
xlabel('x');
ylim([-0.5, 1])
ylabel('Response');
title('KO RF radial profile per neuron');
ax = gca;
ax.FontSize = 20;
ax.Box = 'off';
ax.LineWidth = 2;
%ax.YScale = 'log'; 

%%
% OFF cells
% ON cells
[radial_profile_wt_OFF, r_centers_wt] = compute_radial_profile_rf (spatial_wt_stack(:,:,is_OFF_wt), radius, dr);
[radial_profile_ko_OFF, r_centers_ko] = compute_radial_profile_rf (spatial_ko_stack(:,:,is_OFF_ko), radius, dr);


% Plot per-FOV radial profiles and grand mean for WT and KO
figure;
tiledlayout(2,1);

% WT
nexttile; hold on;

plot(radial_profile_wt_OFF', 'Color', [0.7 0.7 1]);     % individual FOVs
plot(mean(radial_profile_wt_OFF,1), 'k', 'LineWidth', 2);   % grand mean
xlabel('x ');
ylabel('Response');
title('WT RF radial profile per neuron');
box off;


% KO
nexttile; hold on;
plot(radial_profile_ko_OFF', 'Color', [1 0.7 0.7]);     % individual FOVs
plot(mean(radial_profile_ko_OFF)', 'r', 'LineWidth', 2);   % grand mean
xlabel('x)');
ylabel('Response');
title('KO RF radial profile per neuron');
box off;

% Avg on and OFF on same plot
figure; 
tiledlayout(2,1);

nexttile; hold on;
plot(mean(radial_profile_wt_ON,1), 'k', 'LineWidth', 2);   % grand mean
plot(mean(radial_profile_ko_ON)', 'r', 'LineWidth', 2);   % grand mean
xlabel('x ');
ylabel('Response');
title('WT RF mean radial profile ON SACs');
box off;



nexttile; hold on;
plot(mean(radial_profile_wt_OFF,1), 'k', 'LineWidth', 2);   % grand mean
plot(mean(radial_profile_ko_OFF)', 'r', 'LineWidth', 2);   % grand mean
xlabel('x ');
ylabel('Response');
title('WT RF mean radial profile OFF SACs');
box off;




title('WT RF mean radial profile OFF SACs');
box off;


%% Compare spatial RF + radial profile for selected WT and KO cells
% Edit indices below: cell numbers in the full wt / ko arrays (not SNR-subset index)
cell_idx_wt = 170;
cell_idx_ko = 167;
radius = 40;   % pixels
dr = 1;        % radial bin width (pixels)
pixelSize_um = 10;

plot_SAC_RF_and_radial_pair(wt, ko, cell_idx_wt, cell_idx_ko, ...
    'Radius', radius, 'Dr', dr, 'PixelSize_um', pixelSize_um, ...
    'ShowCenterMask', true);


%% functions
function plot_SAC_RF_and_radial_pair(wt, ko, idx_wt, idx_ko, varargin)
    % plot_SAC_RF_and_radial_pair  Spatial RF + radial average for one WT and one KO cell.
    %
    %   plot_SAC_RF_and_radial_pair(wt, ko, idx_wt, idx_ko)
    %   plot_SAC_RF_and_radial_pair(..., 'Radius', 40, 'Dr', 1, ...
    %       'PixelSize_um', 10, 'ShowCenterMask', true)
    %
    % idx_wt / idx_ko are indices into the full wt / ko struct arrays.

    p = inputParser;
    addParameter(p, 'Radius', 40, @isnumeric);
    addParameter(p, 'Dr', 1, @isnumeric);
    addParameter(p, 'PixelSize_um', 10, @isnumeric);
    addParameter(p, 'ShowCenterMask', true, @islogical);
    addParameter(p, 'Clim', [-0.3 0.3], @(x) isnumeric(x) && numel(x) == 2);
    parse(p, varargin{:});
    radius = p.Results.Radius;
    dr = p.Results.Dr;
    pixelSize_um = p.Results.PixelSize_um;
    show_mask = p.Results.ShowCenterMask;
    clim = p.Results.Clim;

    col_wt = [0 0 0];
    col_ko = [144 0 0] / 255;

    [rf_wt, mask_wt, info_wt] = get_sac_spatial_rf(wt, idx_wt);
    [rf_ko, mask_ko, info_ko] = get_sac_spatial_rf(ko, idx_ko);

    [prof_wt, r_pix] = compute_radial_profile_rf(reshape(rf_wt, [size(rf_wt,1), size(rf_wt,2), 1]), radius, dr);
    [prof_ko, ~]      = compute_radial_profile_rf(reshape(rf_ko, [size(rf_ko,1), size(rf_ko,2), 1]), radius, dr);
    r_um = r_pix * pixelSize_um;

    figure('Name', sprintf('SAC RF compare: WT cell %d vs KO cell %d', idx_wt, idx_ko));
    tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

    plot_sac_spatial_tile(rf_wt, mask_wt, info_wt, clim, show_mask, 'WT');
    plot_sac_spatial_tile(rf_ko, mask_ko, info_ko, clim, show_mask, 'KO');

    nexttile(3); hold on;
    plot(r_um, prof_wt, 'Color', col_wt, 'LineWidth', 2);
    xlabel('Radius (\mum)');
    ylabel('RF amplitude');
    title(sprintf('WT cell %d radial profile (%s)', idx_wt, info_wt.onoff));
    style_axes();

    nexttile(4); hold on;
    plot(r_um, prof_ko, 'Color', col_ko, 'LineWidth', 2);
    xlabel('Radius (\mum)');
    ylabel('RF amplitude');
    title(sprintf('KO cell %d radial profile (%s)', idx_ko, info_ko.onoff));
    style_axes();

    sgtitle(sprintf('WT cell %d  |  KO cell %d', idx_wt, idx_ko));
end

function plot_sac_spatial_tile(rf, mask, info, clim, show_mask, genotype_label)
    nexttile; hold on;
    imagesc(rf, clim);
    if show_mask && ~isempty(mask)
        if any(size(rf) ~= size(mask))
            mask = imresize(logical(mask), size(rf), 'nearest');
        end
        contour(double(mask), [0.5 0.5], 'r', 'LineWidth', 1.5);
    end
    axis image;
    try
        colormap(gca, flipud(othercolor('RdBu11')));
    catch
        colormap(gca, jet);
    end
    title(sprintf('%s cell %d (%s)', genotype_label, info.idx, info.onoff), 'FontSize', 12);
    xlabel('pixels');
    ylabel('pixels');
    if ~isempty(info.rec_id)
        subtitle(char(info.rec_id), 'FontSize', 9);
    end
    style_axes();
end

function [rf, mask, info] = get_sac_spatial_rf(cells, idx)
    info = struct('idx', idx, 'onoff', 'unknown', 'rec_id', '', 'valid', false);
    rf = [];
    mask = [];

    if idx < 1 || idx > numel(cells)
        error('Cell index %d is out of range (1..%d).', idx, numel(cells));
    end

    c = cells(idx);
    if isfield(c, 'is_ON') && ~isempty(c.is_ON)
        info.onoff = ternary(c.is_ON, 'ON', 'OFF');
    end
    if isfield(c, 'rec_id') && ~isempty(c.rec_id)
        info.rec_id = char(string(c.rec_id));
    end

    if isfield(c, 'split_rf') && ~isempty(c.split_rf) && isfield(c.split_rf, 'spatial') ...
            && ~isempty(c.split_rf.spatial)
        rf = c.split_rf.spatial;
        info.valid = true;
    elseif isfield(c, 'gaussian_props') && isstruct(c.gaussian_props) ...
            && isfield(c.gaussian_props, 'RFaroundpeak') ...
            && ~isempty(c.gaussian_props.RFaroundpeak)
        rf = c.gaussian_props.RFaroundpeak;
        info.valid = true;
    else
        error('Cell %d has no spatial RF (split_rf.spatial or gaussian_props.RFaroundpeak).', idx);
    end

    if isfield(c, 'gaussian_props') && isstruct(c.gaussian_props) ...
            && isfield(c.gaussian_props, 'center_mask')
        mask = c.gaussian_props.center_mask;
    end
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end

function style_axes()
    ax = gca;
    ax.FontSize = 20;
    ax.Box = 'off';
    ax.LineWidth = 2;
end

function plot_SACs_RF_with_center_mask(cells, idx_SNR, is_ON, fig_title)
    tiles_per_fig = 20;
    n_cols = 4;
    n_rows = 5;   % 4 x 5 = 20
    % Collect valid cells
    idx_valid = [];
    for ii = 1:numel(idx_SNR)
        i = idx_SNR(ii);
        g = cells(i).gaussian_props;
        if ~isstruct(g) || isempty(g), continue; end
        if ~isfield(g, 'RFaroundpeak') || isempty(g.RFaroundpeak), continue; end
        if ~isfield(g, 'center_mask') || isempty(g.center_mask), continue; end
        idx_valid(end+1) = ii; %#ok<AGROW>
    end
    if isempty(idx_valid)
        warning('No valid SAC RFs with center masks for %s.', fig_title);
        return;
    end
    n_plot = numel(idx_valid);
    n_figs = ceil(n_plot / tiles_per_fig);
    for f = 1:n_figs
        idx_start = (f - 1) * tiles_per_fig + 1;
        idx_end   = min(f * tiles_per_fig, n_plot);
        this_batch = idx_valid(idx_start:idx_end);
        n_this = numel(this_batch);
        figure('Name', sprintf('%s (%d/%d)', fig_title, f, n_figs));
        clf;
        tiledlayout(n_rows, n_cols, 'Padding', 'compact', 'TileSpacing', 'compact');
        for q = 1:n_this
            ii = this_batch(q);
            i = idx_SNR(ii);
            g = cells(i).gaussian_props;
            rf_i   = g.RFaroundpeak;
            mask_i = logical(g.center_mask);
            if any(size(rf_i) ~= size(mask_i))
                mask_i = imresize(mask_i, size(rf_i), 'nearest');
            end
            nexttile;
            imagesc(rf_i, [-0.3 0.3]);
            hold on;
            contour(double(mask_i), [0.5 0.5], 'r', 'LineWidth', 1.5);
            hold off;
            try
                colormap(gca, flipud(othercolor('RdBu11')));
            catch
                colormap(gca, jet);
            end
            axis image off;
            onoff = 'OFF';
            if is_ON(ii), onoff = 'ON'; end
            title(sprintf('cell %d (%s)', i, onoff), 'FontSize', 8);
        end
        sgtitle(sprintf('%s: RF + centre mask (red) — figure %d/%d', ...
            fig_title, f, n_figs));
    end
end


function fov_id = get_fov_id(cell_data, genotype_label)
    % FOV = recording; prefix genotype so WT/KO levels are distinct (as in rf_ON_DSGCs)
    if isfield(cell_data, 'rec_id') && ~isempty(cell_data.rec_id)
        rec = char(string(cell_data.rec_id));
    elseif isfield(cell_data, 'retina_id') && ~isempty(cell_data.retina_id)
        rec = char(string(cell_data.retina_id));
    else
        rec = 'unknown';
    end
    fov_id = sprintf('%s_%s', genotype_label, rec);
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

