function show_average_SACs_RF_by_FOV(data,idx_SNR, isON)
     % data: e.g. wt or ko

    % WT: average spatial RF per recording (using SNR-selected cells), split into ON and OFF
    rec_id_wt_all = {data(idx_SNR).rec_id};
    [unique_rec_wt, ~, ic_wt] = unique(rec_id_wt_all);
    avg_spatial_wt_byrec = cell(numel(unique_rec_wt),1);
    avg_spatial_wt_ON_byrec = cell(numel(unique_rec_wt),1);
    avg_spatial_wt_OFF_byrec = cell(numel(unique_rec_wt),1);
    
    for rr = 1:numel(unique_rec_wt)
        this_idx = idx_SNR(ic_wt == rr);
        % all cells (ON + OFF) for compatibility with downstream analyses
        if ~isempty(this_idx)
            spatial_cells_all = arrayfun(@(i) data(i).split_rf.spatial, this_idx, ...
                'UniformOutput', false);
            stack_all = cat(3, spatial_cells_all{:});
            avg_spatial_wt_byrec{rr} = mean(stack_all, 3);
        else
            avg_spatial_wt_byrec{rr} = [];
        end
    
        % ON cells only
        this_idx_ON = this_idx(isON(this_idx));
        if ~isempty(this_idx_ON)
            spatial_cells_ON = arrayfun(@(i) data(i).split_rf.spatial, this_idx_ON, ...
                'UniformOutput', false);
            stack_ON = cat(3, spatial_cells_ON{:});
            avg_spatial_wt_ON_byrec{rr} = mean(stack_ON, 3);
        else
            avg_spatial_wt_ON_byrec{rr} = [];
        end
    
        % OFF cells only
        this_idx_OFF = this_idx(~isON(this_idx));
        if ~isempty(this_idx_OFF)
            spatial_cells_OFF = arrayfun(@(i) data(i).split_rf.spatial, this_idx_OFF, ...
                'UniformOutput', false);
            stack_OFF = cat(3, spatial_cells_OFF{:});
            avg_spatial_wt_OFF_byrec{rr} = mean(stack_OFF, 3);
        else
            avg_spatial_wt_OFF_byrec{rr} = [];
        end
    end
    
    % visualize WT ON cells per recording
    figure;
    tiledlayout('flow');
    for rr = 1:numel(unique_rec_wt)
        if isempty(avg_spatial_wt_ON_byrec{rr})
            continue;
        end
        nexttile;
        imagesc(avg_spatial_wt_ON_byrec{rr}, [-0.3 0.3]);
        axis image;
        colormap(flipud(othercolor("RdBu11")));
        colorbar;
        title(sprintf('ON rec %s', unique_rec_wt{rr}));
    end
    
    % visualize WT OFF cells per recording
    figure;
    tiledlayout('flow');
    for rr = 1:numel(unique_rec_wt)
        if isempty(avg_spatial_wt_OFF_byrec{rr})
            continue;
        end
        nexttile;
        imagesc(avg_spatial_wt_OFF_byrec{rr}, [-0.3 0.3]);
        axis image;
        colormap(flipud(othercolor("RdBu11")));
        colorbar;
        title(sprintf(' OFF rec %s', unique_rec_wt{rr}));
    end

end