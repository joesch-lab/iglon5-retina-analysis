function compute_spatiotemporal_RF(rf, ds, path_rf, make_figures)

    %input
    % e.g.
    % path_rf = '<DATA_ROOT>/SACs_data/wt/rfs_of_20251210-102137_01_using_spks.mat';
    % path_ds = '<DATA_ROOT>/SACs_data/wt/ds_20251210-102137.mat';
    % make_figures = true (default) | false to skip zoo + centroid plots (gabazine)
    
%     load(path_rf)
%     S = load(path_ds);
%     ds = S.ds;

    if nargin < 4 || isempty(make_figures)
        make_figures = true;
    end

    nNeuron = size(rf.filter, 1);
    fprintf('compute_spatiotemporal_RF: %d cells | figures=%d\n', nNeuron, make_figures);
    drawnow;

    %% check if gaussian fit was computed correctly

    has_gauss = isfield(rf, 'gaussianProps') && ~isempty(rf.gaussianProps) ...
        && isfield(rf.gaussianProps, 'peak2noise');
    if ~has_gauss
        fprintf('  No peak2noise — fitting gaussians for %d cells...\n', nNeuron);
        drawnow;
        addpath('<REPO_ROOT>/retina-analysis/gaussian_mixture')
        rf.gaussianProps = RF_gaussian_mixture(rf);
        fprintf('  Gaussian fit done.\n');
        drawnow;
    else
        fprintf('  gaussianProps already present (%d entries)\n', numel(rf.gaussianProps));
    end

    %%
    % split spatio temporal
    if isfield(rf, 'split') && ~isempty(rf.split)
        fprintf('  Using existing rf.split (%d entries)\n', numel(rf.split));
        split = rf.split;
    else
        fprintf('  Splitting spatiotemporal RFs for %d cells...\n', nNeuron);
        drawnow;
        split = batchsplit_spatiotemporal(rf);
        fprintf('  Split done.\n');
        drawnow;
    end
   
    %% Get only idx of cells where gaussian fit worked
    % for SACs where ROi detection gets lot of noise
    
    idx_good_cells = [];
    
    for i = 1:nNeuron
        if i > numel(rf.gaussianProps)
            break;
        end
        error_i = rf.gaussianProps(i).error;
        if isempty(error_i)
            idx_good_cells = [idx_good_cells, i];
        end
    end
    fprintf('  Good gaussian fits: %d / %d cells\n', numel(idx_good_cells), nNeuron);
    drawnow;
    
    if make_figures
        [parent_folder, file_name, ~] = fileparts(path_rf);
        path_savefig = fullfile(parent_folder, 'figures');
        recording_name = regexp(file_name, '^rfs_of_\d{8}-\d{6}', 'match', 'once');

        figure;
        t = tiledlayout('flow');
        for jj = 1:length(idx_good_cells)

            id_cell = idx_good_cells(jj);
            rf_spatial = squeeze(split(id_cell).spatial);

            nexttile;
            imagesc(rf_spatial, [-0.5 0.5]);

            colormap(flipud(othercolor("RdBu11")));
            title(id_cell)

            axis image
            axis off

        end
        title(t, {
            string(recording_name)
            }, ...
            'FontWeight','bold');

        if ~exist(path_savefig, 'dir')
            mkdir(path_savefig);
        end

        filename_pdf = fullfile(path_savefig, [recording_name '.pdf']);
        filename_fig = fullfile(path_savefig, [recording_name '.fig']);

        exportgraphics(gcf, filename_pdf, 'Resolution', 300);
        savefig(filename_fig);

        %% Look for RFs position
        x_good = ds.centroids(idx_good_cells,1);
        y_good = ds.centroids(idx_good_cells,2);

        figure;

        imagesc(ds.mean_image);
        colormap(gray);
        axis image;
        axis off;
        hold on;

        scatter(x_good, y_good, ...
                30, ...
                'r', ...
                'filled', ...
                'MarkerEdgeColor','k', ...
                'LineWidth',0.8);

        title(sprintf('Good cells (n = %d)', numel(idx_good_cells)));

        filename_pdf = fullfile(path_savefig, [recording_name '_centroids.pdf']);
        exportgraphics(gcf, filename_pdf, 'Resolution', 300);
    end

    %% Save rf again
    
    rf.split = split;
    rf.good_cells = idx_good_cells;
    
    fprintf('  Saving rf to %s ...\n', path_rf);
    drawnow;
    save(path_rf,'rf', '-v7.3');
    fprintf('  Saved rf.\n');
    drawnow;

    if make_figures
        close all;
    end 
    
    %% HELPER FUNCTIONS
    
    function c = redblue(m)
    %REDBLUE    Shades of red and blue color map
    %   REDBLUE(M), is an M-by-3 matrix that defines a colormap.
    %   The colors begin with bright blue, range through shades of
    %   blue to white, and then through shades of red to bright red.
    %   REDBLUE, by itself, is the same length as the current figure's
    %   colormap. If no figure exists, MATLAB creates one.
    %
    %   For example, to reset the colormap of the current figure:
    %
    %             colormap(redblue)
    %
    %   See also HSV, GRAY, HOT, BONE, COPPER, PINK, FLAG,
    %   COLORMAP, RGBPLOT.
    
    %   Adam Auton, 9th October 2009
    
    if nargin < 1, m = size(get(gcf,'colormap'),1); end
    
    if (mod(m,2) == 0)
        % From [0 0 1] to [1 1 1], then [1 1 1] to [1 0 0];
        m1 = m*0.5;
        r = (0:m1-1)'/max(m1-1,1);
        g = r;
        r = [r; ones(m1,1)];
        g = [g; flipud(g)];
        b = flipud(r);
    else
        % From [0 0 1] to [1 1 1] to [1 0 0];
        m1 = floor(m*0.5);
        r = (0:m1-1)'/max(m1,1);
        g = r;
        r = [r; ones(m1+1,1)];
        g = [g; 1; flipud(g)];
        b = flipud(r);
    end
    
    c = [r g b];
    
    end

end