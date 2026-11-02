function [data] = group_data(in_path, in_savename, type_responses)
%GROUP_DATA:  This function si used to iterate throw and initial folfer, and
%looks for data obtained from Data_Gathering and group them in one matlab
%structure. e.g. input can be"
% '<DATA_ROOT>/thy1jrgeco8.5' which is a folder
% where all control imaging are stored
%  
% Examples of input: in_path = 'path to my data'
% in_savename = 'name of my dataset grouped'
% type_responses = 'ds_' 'dsi_'
% 
% output is a new matlabs tructure that get saved in the same path in a new
% folder "grouped_data"

    data = [];

    if ~exist(in_path, 'dir')
       % folder does not exist.
       warningMessage = sprintf('Warning: file does not exist:\n%s', in_path);
       uiwait(msgbox(warningMessage));
    
    else
        % folder exist
        file_list = dir(in_path);
        
        % iterate through ds files and group them
        for file_i = 1:size(file_list,1)
            if contains(file_list(file_i).name, type_responses)
                load(fullfile(in_path,file_list(file_i).name))
                if strcmp(type_responses, 'ds_')
                    if isfield(ds, 'alignment')
                        data = [data; ds];
                    else
                        ds.alignment = [];
                        data = [data; ds];
                    end
                else if strcmp(type_responses,'dsi_')
                    if ~isfield(dsi,'aligned_ds')  
                        dsi.aligned_ds = [];
                    end
                    data = [data; dsi];
                end
                % close ds 
                clear ds 
            end
        end
    end

    % save data
    save_folder = fullfile(in_path, 'grouped_data');
    if ~exist(save_folder, 'dir')
       mkdir(save_folder)
    end

    savefile = fullfile(save_folder, in_savename);
  
    save(savefile ...
        , 'data', '-v7.3')

    

end

