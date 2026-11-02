function [centSize_ds,surrSize_ds,ratio_CS] = get_area_center_surround_ON_cells(centermask,surroundmask,idx_DS,idx_SNR_ds,idx_ON,rf_aroundpeak)

    %%funct inputs - example inputs
    % centermask = centermask_wt;
    % surroundmask = surroundmask_wt;
    % idx_DS = idx_DS_wt;
    % idx_not_ds = idx_wt_not_ds;
    % idx_SNR_ds = idx_wt_SNR_ds;
    % idx_SNR_not_ds = idx_wt_SNR_not_ds;
    
    % center
    centermask_ds = centermask(idx_DS);
    % select by SNR
    centermask_ds_snr = centermask_ds(idx_SNR_ds);
    
    
    %surround
    surroundmask_ds = surroundmask(idx_DS);
    % select by SNR
    surroundmask_ds_snr = surroundmask_ds(idx_SNR_ds);
    
    % rf_aroundpeak
    rf_aroundpeak_ds = rf_aroundpeak(idx_DS);
    rf_aroundpeak_ds_snr = rf_aroundpeak_ds(idx_SNR_ds);


    % ON ds cells only
    centermask_ds_snr = centermask_ds_snr(idx_ON);
    surroundmask_ds_snr = surroundmask_ds_snr(idx_ON);
    rf_aroundpeak_ds_snr = rf_aroundpeak_ds_snr(idx_ON);

    
    % DS cells
    centSize_ds = [];
    surrSize_ds = [];
    ratio_CS = [];
    for kk = 1:size(centermask_ds_snr,2)
    
        centmaski = centermask_ds_snr{1,kk};
        surroundmaski = surroundmask_ds_snr{1,kk};
        rfski = rf_aroundpeak_ds_snr{1,kk};
        centSize = nnz(centmaski);
        surrSize = nnz(surroundmaski);
        
        % strength
        
        centStrength = abs(sum(rfski(logical(centmaski)), 'all'));
        surrStrength = abs(sum(rfski(logical(surroundmaski)), 'all'));
        scRatio = surrStrength./centStrength;
    
        centSize_ds = [centSize_ds; centSize];
        surrSize_ds = [surrSize_ds; surrSize];
        ratio_CS = [ratio_CS; scRatio];
    
    end

end