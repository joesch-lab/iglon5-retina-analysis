% Run DSI in case of multiple days recordings
% This script calls the main_computeDSI scrip and compute dsi for every
% recordings. Save figures in a folder.

%% Inputs
clear;
in_path = '<DATA_ROOT>/bar_speeds_analysis/wt';
type_of_recording = 'all_dsi_fezf1_ctr.mat';
if_slow = true;


%% run 

if if_slow == false
     % 500 um/s
    files = dir(fullfile(in_path,'ds'));
    
    save_folder = fullfile(in_path, 'dsi');
    fig_folder = fullfile(in_path, 'figs');
    
    if ~exist(save_folder, 'dir')
       mkdir(save_folder)
    end
    
    if ~exist(fig_folder, 'dir')
       mkdir(fig_folder)
    end
    
    
    for i_file = 1: size(files,1)
    
        i_fileName = files(i_file).name;  
            
        if contains(i_fileName, 'ds_') == 1
            recording = extractAfter(i_fileName, 'ds_'); 
            i_path_file = fullfile(in_path, 'ds', i_fileName);
            load(i_path_file)
    
            filename = strcat('dsi_', recording);
            path = fullfile(save_folder, filename); 
    
            if  ~exist(path, 'file')
    
                % run main file for dsi
                    main_computeDSI
                    
                   disp("End of run for dataset:")
                    disp(path)
                     save(path, 'dsi')
    
            end
                    
            % save pdf
            pdfFilename = strcat(recording,'.pdf');
            pdfFileSave = fullfile(fig_folder, pdfFilename);
            if ~exist(pdfFileSave, 'file')
                saveAllFiguresToPDF(pdfFileSave)
            end
        
            close all
            clearvars -except  in_path  type_of_recording files save_folder fig_folder
            
            
        end
    end
else

    files = dir(fullfile(in_path,'ds'));
    
    save_folder = fullfile(in_path, 'dsi_slow');
    fig_folder = fullfile(in_path, 'figs_slow');
    
    if ~exist(save_folder, 'dir')
       mkdir(save_folder)
    end
    
    if ~exist(fig_folder, 'dir')
       mkdir(fig_folder)
    end
    
    
    for i_file = 1: size(files,1)
    
        i_fileName = files(i_file).name;  
            
        if contains(i_fileName, 'ds_') == 1
            recording = extractAfter(i_fileName, 'ds_'); 
            i_path_file = fullfile(in_path, 'ds', i_fileName);
            load(i_path_file)


            % check if slow bar data exist
            type_stim = 'big_bar'; % can be also 'grating' 'big_bar'
            speed =100; % medium speed is 200, 100 and 400
            index = find(strcmp({ds.responses.type}, type_stim)==1); 
            for ii = 1: size(index,2)
                i_index= index(ii);
                if ds.responses(i_index).stim_data.options.specParams.speed == speed 
                    slowdata = ds.responses(i_index);
                    %i_index
                end
            end
             
            if exist('slowdata', 'var')
            
        
                filename = strcat('dsi_slow_', recording);
                path = fullfile(save_folder, filename); 
        
                if  ~exist(path, 'file')
        
                    % run main file for dsi
                        main_computeDSI
                        
                       disp("End of run for dataset:")
                        disp(path)
                        save(path, 'dsi')
        
                end
                        
                % save pdf
                pdfFilename = strcat(recording,'.pdf');
                pdfFileSave = fullfile(fig_folder, pdfFilename);
                if ~exist(pdfFileSave, 'file')
                    saveAllFiguresToPDF(pdfFileSave)
                end
            
                close all
                clearvars -except  in_path  type_of_recording files save_folder fig_folder
                
    
            end
        end
    end

end




