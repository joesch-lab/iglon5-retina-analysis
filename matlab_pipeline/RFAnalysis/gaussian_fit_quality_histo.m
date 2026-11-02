% Plot comparison of fit (R-squared for WT and KO)

clear;

% Load RF/DS data (wild-type example; adjust path if needed)
data_wt = load('<DATA_ROOT>/thy1jrgeco8.5/rf/all_rf_wt.mat').data;
data_ko = load('<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf/all_rf_hom.mat').data;

%%
gprops_wt = get_R_squared(data_wt);
gprops_ko = get_R_squared(data_ko);

%DS index + significance
idx_DS = find(data_wt.DSIs > 0.3 & data_wt.DSPs < 0.05);

% WT
% Peak-to-noise (log) as in other scripts
peak2noiselog = {gprops_wt.peak2noise_log};
peak2noiselog(cellfun(@isempty, peak2noiselog)) = {0}; % Replace empty cells with zero
peak2noiselog = cell2mat(peak2noiselog);

peak2noiselog_ds = peak2noiselog(1, idx_DS);
idx_SNR_ds = find(peak2noiselog_ds > 15);
idx_final = idx_DS(idx_SNR_ds); % indices of DS cells with good SNR

R2_cs_all = [gprops_wt.R2_cs];
gprops_ds = gprops_wt(idx_final);
R2_cs_ds  = [gprops_ds.R2_cs];
SNR_ds_wt = [gprops_ds.peak2noise_log];

% KO
%DS index + significance
idx_DS_ko = find(data_ko.DSIs > 0.3 & data_ko.DSPs < 0.05);

% Peak-to-noise (log) as in other scripts
peak2noiselog_ko = {gprops_ko.peak2noise_log};
peak2noiselog_ko(cellfun(@isempty, peak2noiselog_ko)) = {0}; % Replace empty cells with zero
peak2noiselog_ko = cell2mat(peak2noiselog_ko);

peak2noiselog_ko_ds = peak2noiselog_ko(1, idx_DS_ko);
idx_SNR_ds_ko = find(peak2noiselog_ko_ds > 15);
idx_final_ko = idx_DS_ko(idx_SNR_ds_ko); % indices of DS cells with good SNR

R2_cs_all_ko = [gprops_ko.R2_cs];
gprops_ds_ko = gprops_ko(idx_final_ko);
R2_cs_ds_ko  = [gprops_ds_ko.R2_cs];
SNR_ds_ko  = [gprops_ds_ko.peak2noise_log];

%% Plot 

plot_histogram_comparison(R2_cs_ds,R2_cs_ds_ko,[],'R^2', 0.03);
%%
plot_histogram_comparison(peak2noiselog(peak2noiselog>15),peak2noiselog_ko(peak2noiselog_ko>15),[],'SNR', 1);

%%
plot_histogram_comparison(SNR_ds_wt,SNR_ds_ko,[],'SNR', 0.5);

%% Auxiliary funct:
function gprops = get_R_squared(data)
    % R squared computed as in Gupta 2023;
    gprops = data.gaussfit_data;
    
    
    n = numel(gprops);
    for i = 1:n
        RF = gprops(i).RFaroundpeak;   % data image
        [nrow, ncol] = size(RF);
        % Build xdata in the format Gaussian_Rot_center expects
        [xgrid, ygrid] = meshgrid(1:ncol, 1:nrow);
        xdata = zeros(nrow, ncol, 2);
        xdata(:,:,1) = xgrid;   % X coordinates
        xdata(:,:,2) = ygrid;   % Y coordinates
        % Skip if no center
        if ~isfield(gprops(i), 'center') || isempty(gprops(i).center)
            gprops(i).R2_c  = NaN;
            gprops(i).R2_cs = NaN;
            gprops(i).dR2   = NaN;
            continue;
        end
        % ----- Build model images from Gaussian parameters -----
        model_c = Gaussian_Rot_center(gprops(i).center, xdata);
        has_surr = isfield(gprops(i), 'surround') && ~isempty(gprops(i).surround);
        if has_surr
            model_cs = Gaussian_Sum_Rot_center_surround_sep( ...
                [gprops(i).center, gprops(i).surround], xdata);
        else
            model_cs = model_c;
        end
        model_c  = reshape(model_c,  size(RF));
        model_cs = reshape(model_cs, size(RF));
        % ----- Crop to RF bounding box (like in *_properties_circular) -----
        cmask = gprops(i).center_mask > 0;
        [r,c] = find(cmask);
        minrow = min(r); maxrow = max(r);
        mincol = min(c); maxcol = max(c);
        RF_crop      = RF(minrow:maxrow,      mincol:maxcol);
        model_c_crop = model_c(minrow:maxrow, mincol:maxcol);
        if has_surr
            smask = gprops(i).surround_mask > 0;
            [rs,cs] = find(smask);
            minrow = min([minrow; rs]);
            maxrow = max([maxrow; rs]);
            mincol = min([mincol; cs]);
            maxcol = max([maxcol; cs]);
            RF_crop      = RF(minrow:maxrow,      mincol:maxcol);
            model_c_crop = model_c(minrow:maxrow, mincol:maxcol);
            model_cs_crop= model_cs(minrow:maxrow, mincol:maxcol);
        else
            model_cs_crop = model_c_crop;
        end
        % ----- Compute R² values -----
        y     = RF_crop(:);
        ymean = mean(y);
        SStot = sum((y - ymean).^2);
        % center-only
        yhat_c   = model_c_crop(:);
        SSres_c  = sum((yhat_c - y).^2);
        R2_c     = 1 - SSres_c / SStot;
        % center+surround
        yhat_cs  = model_cs_crop(:);
        SSres_cs = sum((yhat_cs - y).^2);
        R2_cs    = 1 - SSres_cs / SStot;
        gprops(i).R2_c  = R2_c;
        gprops(i).R2_cs = R2_cs;
        gprops(i).dR2   = R2_cs - R2_c;
    end
end