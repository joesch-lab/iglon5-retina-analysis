% Needs to first run rf_of_dsCells, is used tp group data
function data = group_data_rf(in_path, savename)
    % example input
    % in_path = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf';
    %     savename = 'all_rf_hom.mat';

    % Add Div repository
    addpath '<REPO_ROOT>/analysis_retina_from_Div/RFAnalysis';
    addpath '<REPO_ROOT>/analysis_retina_from_Div/from_mathworks_file_exchange/othercolor';
    addpath '<REPO_ROOT>/analysis_retina_from_Div/utils';
    addpath '<REPO_ROOT>/analysis_retina_from_Div';
    
    
    files = dir(in_path);
    
    %init
    data = struct;
    dsi_all = [];
    dsp_all = [];
    fit_params = [];
    theta_all = [];
    i_FOVs = [];
    in_FOV = 0;
    spltrfs = [];
    norm_filt = [];
    gaussfit_data = [];
    id_ON_and_ONOFF = [];
    
    % load and loop
    for ff = 1:size(files,1)
        
        file = files(ff);
        if contains(file.name, 'rfs_')
            pathrf = fullfile(in_path,file.name);  
            load(pathrf)
    
            % Extract timestamp using regular expressions
            tokens = regexp(pathrf, 'rfs_of_(\d{8}-\d{6})', 'tokens');
            disp(tokens)
            in_FOV = in_FOV + 1;
            if ~isempty(tokens)
                timestamp = tokens{1}{1}; % Extracted timestamp
            
                % Construct file path
                path_print_ds = fullfile(in_path,'/ds/ds_%s.mat');
                path_print_dsi = fullfile(in_path,'/dsi/dsi_%s.mat');
                ds_path = sprintf(path_print_ds, timestamp);
                dsi_path = sprintf(path_print_dsi, timestamp);
           
                load(ds_path);

                
                load(dsi_path);
            end
            
            % normalize filter
            norm_filter = normalize_filter(rf.filter, rf.filter_opt);

            if ~isfield(rf, 'fit_param')
                rf.fit_param = [];

            end

            % get ON and ON OFF dsi indexes
            %0 = not DS
            %1 = ON DS
            %2 = ON-OFF DS
            nCells = size(dsi.cell_activity,1);
            cell_id = zeros(nCells,1);

            % Convert relative ON and ONOFF indices to absolute indices
            ON_abs     = dsi.idx_above_thr(dsi.aligned_ds.on_idxs);
            ONOFF_abs  = dsi.idx_above_thr(dsi.aligned_ds.on_off_idxs);
            
            % Assign labels
            cell_id(ON_abs)    = 1;
            cell_id(ONOFF_abs) = 2;
     
    
            % construct new data
            dsi_all = [dsi_all; dsi.DSIs];
            dsp_all = [dsp_all;dsi.DSp];
            fit_params = [fit_params rf.fit_param];
            theta_all = [theta_all;dsi.vecTheta];
            i_FOVs = [i_FOVs; ones(size(dsi.DSIs,1),1)*in_FOV];
            spltrfs = [spltrfs rf.splitrf];
            %norm_filt = [norm_filt; norm_filter];
            gaussfit_data = [gaussfit_data rf.gaussianProps];
            id_ON_and_ONOFF = [id_ON_and_ONOFF; cell_id];
    
        end
    end
    
    %%
    
    data.DSIs = dsi_all;
    data.DSPs = dsp_all;
    data.fit_param = fit_params;
    data.theta = theta_all;
    data.FOVs = i_FOVs;
    data.splitrf = spltrfs;
    %data.normfilt = norm_filt;
    data.gaussfit_data = gaussfit_data;
    data.id_ON_and_ONOFF = id_ON_and_ONOFF;
    
    save_path = fullfile(in_path,savename);
    save(save_path, "data","-v7.3");
    
end

