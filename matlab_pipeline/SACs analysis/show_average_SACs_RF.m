function [spatial_wt_stack, spatial_ko_stack] = show_average_SACs_RF(wt,ko,idx_wt_SNR,idx_ko_SNR,bool_wt,bool_ko)

        % WT
    idx_wt_SNR = idx_wt_SNR(:)'; % ensure row
    spatial_wt_cells = arrayfun(@(i) wt(i).split_rf.spatial, idx_wt_SNR, ...
        'UniformOutput', false);
    spatial_wt_stack = cat(3, spatial_wt_cells{:});
    avg_spatial_wt_ON = mean(spatial_wt_stack(:,:,bool_wt), 3);
    avg_spatial_wt_OFF = mean(spatial_wt_stack(:,:,~bool_wt), 3);
    
    
    % KO
    idx_ko_SNR = idx_ko_SNR(:)'; % ensure row
    spatial_ko_cells = arrayfun(@(i) ko(i).split_rf.spatial, idx_ko_SNR, ...
        'UniformOutput', false);
    spatial_ko_stack = cat(3, spatial_ko_cells{:});
    avg_spatial_ko_ON = mean(spatial_ko_stack(:,:,bool_ko), 3);
    avg_spatial_ko_OFF = mean(spatial_ko_stack(:,:,~bool_ko), 3);
    
    % Quick visualization of average spatial RFs (WT vs KO) for ON
    figure;
    tiledlayout(1,2);
    
    nexttile;
    if ~isempty(avg_spatial_wt_ON)
        imagesc(avg_spatial_wt_ON, [-0.3 0.3]);
        title('WT avg spatial RF ON SACs');
        axis image;
        colormap(flipud(othercolor("RdBu11")));
        colorbar;
    end
    
    nexttile;
    if ~isempty(avg_spatial_ko_ON)
        imagesc(avg_spatial_ko_ON, [-0.3 0.3]);
        title('KO avg spatial RF ON SACs');
        axis image;
        colormap(flipud(othercolor("RdBu11")));
        colorbar;
    end
    
    % Quick visualization of average spatial RFs (WT vs KO) for OFF
    figure;
    tiledlayout(1,2);
    
    nexttile;
    if ~isempty(avg_spatial_wt_OFF)
        imagesc(avg_spatial_wt_OFF, [-0.3 0.3]);
        title('WT avg spatial RF OFF SACs');
        axis image;
        colormap(flipud(othercolor("RdBu11")));
        colorbar;
    end
    
    nexttile;
    if ~isempty(avg_spatial_ko_OFF)
        imagesc(avg_spatial_ko_OFF, [-0.3 0.3]);
        title('KO avg spatial RF OFF SACs');
        axis image;
        colormap(flipud(othercolor("RdBu11")));
        colorbar;
    end




end