function [good_clean, ON_Cells_bool, OFF_Cells_bool] = clean_SACs_data(ds,rf, data_path)

    % This script does:
    % 1) check for overlapping ROI in SACs RFs and remove them.
    % 2) Carachterize and classify RF in ON and OFF cells
    
    % inputs:
    % ds, rf
    
    % output:
    % good_clean, ON_Cells_bool, OFF_Cells_bool

    % save figs
    if exist('data_path', 'var')
        save_fig = true;
        [parentFolder, filename_rec, ~] = fileparts(data_path);
        path_save = fullfile(parentFolder,'figures');
        if ~isfolder(path_save)
            disp('Creating figures saving dir')
            mkdir(path_save) 
        end
    end
    
    coords = ds.centroids(rf.good_cells,:);
    
    
    %% 1) check for overlapping ROI in SACs RFs and remove them
    
    % Build ROI mask for cells with good RF (SNR > 15)
    good = rf.good_cells(:)';          % indices into ds.stat and rf.gaussProps
    nGood = numel(good);
    
    Ly = max(ds.ops.yrange);
    Lx = max(ds.ops.xrange);
    
    masks = false(Ly, Lx, nGood);
    figure;
    % imshow(mat2gray(ds.mean_image)); hold on;
    for k = 1:nGood
        s = ds.stat{good(k)};          % your Suite2p ROI struct
        idx = sub2ind([Ly, Lx], double(s.ypix), double(s.xpix));
    
        m = false(Ly, Lx);
        m(idx) = true;
        masks(:,:,k) = m;
    
        % visualize over mean image
        cmap = parula(length(rf.good_cells));
        contour(m, [0.5 0.5],  'LineWidth', 2, 'LineColor', cmap(k ,:));
        hold on;
    end
    
    % Compute overlap based on full mask
    % reshape masks to (pixels x nGood)
    M = reshape(masks, [], nGood);     % size: (Ly*Lx) x nGood, logical
    
    % number of shared pixels for each pair (i,j)
    sharedPix = M' * M;                % nGood x nGood, double
    
    overlapMat = sharedPix > 0;        % true if any pixel in common
    overlapMat(1:nGood+1:end) = false; % remove self-overlap on diagonal
    
    %% Use SNR of rf to decide which RF to keep
    snrAll = [];
    
    for ii = good
        snrAll = [snrAll; rf.gaussianProps(ii).peak2noise_log];
    end
    
    G = graph(overlapMat | overlapMat');          % ensure symmetry
    comp = conncomp(G);                           % 1 x nGood, component labels
    
    keep = false(1, nGood);
    nComp = max(comp);
    
    for c = 1:nComp
        idx = find(comp == c);                    % indices of ROIs in this group
        [bestSNR, bestRel] = max(snrAll(idx));    % best SNR in the group
    
        if bestSNR > 15                           % your SNR threshold
            keep(idx(bestRel)) = true;            % keep that single ROI
        end
        % if bestSNR <= 15: drop whole group
    end
    
    keep = keep(:);                               % column logical
    good_clean = good(keep);                      % surviving ROI indices
    
    
    %% Make fig. before and after cleaning
    if save_fig == true

        figure;
        imshow(mat2gray(ds.mean_image)); hold on;
        for k = 1:nGood
            cmap = lines(length(rf.good_cells));
            contour(masks(:,:,k), [0.5 0.5],  'LineWidth', 2, 'LineColor', cmap(k ,:));
        end
        
        filename_pdf = fullfile(path_save, [filename_rec '_all_good_ROIs.pdf']);
        exportgraphics(gcf, filename_pdf, 'Resolution', 300);
        
        figure;
        imshow(mat2gray(ds.mean_image)); hold on;
        idx_keep = find(keep);          % positions 1..nGood
        for t = 1:length(idx_keep)
            idx = idx_keep(t);
            contour(masks(:,:,idx), [0.5 0.5], 'LineWidth', 2, 'LineColor', cmap(t,:));
        end
        
        fullfile(path_save, [filename_rec '_all_good_ROIs_after_cleaning.pdf']);
        exportgraphics(gcf, filename_pdf, 'Resolution', 300);
       
       
        close all;
    end
    %% 2) Carachterize and classify RF in ON and OFF cells
    
    ON_Cells_bool = zeros(size(good_clean,2),1);
    
    
    for i = 1 : length(good_clean)
    
        idx =  good_clean(i);
        srf_i = rf.split(idx).spatial;
        [xsrf, ysrf] = size(srf_i);
        ctrx = round(xsrf/2);
        ctry = round(ysrf/2);
        avg_ctr = mean(srf_i(ctrx-2:ctrx+2, ctry-2:ctry+2),[1,2]); % average centre of the image around 5 pixel by 5
        if avg_ctr > 0
            ON_Cells_bool(i,1) = 1;
        end
        if avg_ctr == 0
            disp('ERROR: centre of the cells is equal to zero')
        end
    end
    
    OFF_Cells_bool = ~ ON_Cells_bool; % opposite of on cell bool
    
    %% Figure to check spatial rf
    
    if save_fig == true

        % ON RFs
        ON_idxs = good_clean(ON_Cells_bool ==1);
        
        figure;
        tiledlayout("flow")
        for i = 1:length(ON_idxs)
            idx =  ON_idxs(i);
            srf_i = rf.split(idx).spatial;
            nexttile;
            imagesc(srf_i, [-0.3 0.3]);
            title(string(idx));
            axis image;
            colormap(flipud(othercolor("RdBu11")));
            colorbar;
        end
        filename_pdf = fullfile(path_save, [filename_rec '_ON_srfs.pdf']);
        exportgraphics(gcf, filename_pdf, 'Resolution', 300);
        
        % OFF RFs
        OFF_idxs = good_clean(OFF_Cells_bool == 1);
        
        figure;
        tiledlayout("flow")
        for i = 1:length(OFF_idxs)
            idx =  OFF_idxs(i);
            srf_i = rf.split(idx).spatial;
            nexttile;
            imagesc(srf_i, [-0.3 0.3]);
            title(string(idx));
            axis image;
            colormap(flipud(othercolor("RdBu11")));
            colorbar;
        end
        
        filename_pdf = fullfile(path_save, [filename_rec '_OFF_srfs.pdf']);
        exportgraphics(gcf, filename_pdf, 'Resolution', 300);

        close all;

    end
end