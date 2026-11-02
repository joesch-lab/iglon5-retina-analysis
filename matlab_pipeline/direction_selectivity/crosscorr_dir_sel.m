% Script for cross-correlation analysis of DS responses, should help
% aligning the data for direction selective responses.

% example of data - loading one single example data 
% cross correlation computed for every direction of one cell initially 

% load data - change inputs here

%%

% change initial path here
% path_in = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom';
% savename = 'all_dsi_IGLON5_hom.mat'; %savename for grouped dsi data

path_in = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/rf';
savename = 'all_dsi_thy1jrgeco_IGLON5_hom.mat'; %savename for grouped dsi data


%% Iterate through directories and get info
ds_path = fullfile(path_in,'ds');
dsi_path = fullfile(path_in,'dsi');

files_dsi = dir(dsi_path);
files_dsi(startsWith({files_dsi.name}, '.') ) = []; 
files_dsi(startsWith({files_dsi.name}, 'grouped') ) = [];

files_ds = dir(ds_path);
files_ds(startsWith({files_ds.name}, '.') ) = []; 
files_ds(startsWith({files_ds.name}, 'grouped') ) = [];

for file = 1:length(files_dsi)
    
    clearvars -except ds_path dsi_path files_ds files_dsi file savename;
    file_name = files_dsi(file).name;
     load(fullfile(dsi_path, file_name))
  
     if  ~isfield(dsi, 'aligned_ds') %| isfield(dsi, 'aligned_ds')
          
         [startidx, endidx] = regexp(file_name,'[0-9]{8}-[0-9]{6}');
         filedate = file_name(startidx:endidx);

         for ff = 1:length(files_ds)

              if contains(files_ds(ff).name, filedate)
                
                  load(fullfile(ds_path, files_ds(ff).name))

                   %%
                    
                    data_cells = dsi.cell_activity(dsi.idx_above_thr,:); % use direction selective cells
                    pref_directions = dsi.PDs(dsi.idx_above_thr); % PD of direction selective cells
                    
                    numDirections = size(dsi.angles,2);
                    numNeurons = size(dsi.idx_above_thr,1);
                    
                    
                    %% Compute it for every cell
                    
                    %aligned_dataset = {};
                    mean_aligned = zeros(numNeurons,size(dsi.cell_activity,2)/numDirections);
                    activity_aligned = zeros(numNeurons,size(dsi.cell_activity,2));
                    vertical_align = [];
                    
                    for i_cell = 1: numNeurons
                        
                    data_by_dir = reshape(data_cells(i_cell,:),[], 8)';
                    
                    % Select the preferred direction as the reference signal for cross-
                    % correlation
                    pref_dir = pref_directions(i_cell);
                    angles = dsi.angles;
                    idx_pref_dir = find(angles==pref_dir);
                    
                    reference = data_by_dir(idx_pref_dir, :); 
                    
                    [aligned_data,lags] = compute_cross_correlation(data_by_dir,reference, numDirections);
                    
                    % Plot for testing purposes
                    % for i_neuron = 1:size(aligned_dataset,1)
                    % 
                    %     figure;
                    %     for i = 1:8
                    %         plot(aligned_data(i,:),'b')
                    %         hold on
                    %     end
                    %     plot(mean(aligned_data),'k', 'LineWidth',3)
                    % 
                    % end
                    
                    %aligned_dataset{i_cell,1} = aligned_data; %data aligned saved in cells
                    
                    mean_aligned(i_cell,:) = mean(aligned_data); % average of the 8 directions aligned, for every cell
                    
                    activity_aligned(i_cell, :) = reshape(aligned_data',[],1);
                    vertical_align = [vertical_align zeros(size(aligned_data,1)) aligned_data];
                    
                    end
                    
                    % % Plot to check alignment with average
                    % figure;
                    % imagesc(mean_aligned)
                    % colormap(redblue)
                    % xlabel('frames')
                    % ylabel('dF/F')
                    % title('Average activity of all directions for every neuron - after alignment')
                    % 
                    % figure;
                    % imagesc(activity_aligned)
                    % xlabel('frames')
                    % ylabel('dF/F')
                    % title('Activity after alignment of directions')
                    % colormap(redblue)
                    
                    %% test and debug
                    
                    % Plot alignment vertically - debug, used to check alignment
                    figure;
                    imagesc(vertical_align)
                    xlabel('frames')
                    ylabel('dF/F')
                    title('Activity after alignment of directions')
                    colormap(redblue)
                    
                    % test different reference - uncomment to plot average for different
                    % references considered
                    
                    % CM = cool(8);
                    % figure;
                    % for jj = 1:8
                    % 
                    % reference = data_by_dir(jj, :);  
                    % 
                    % [aligned_data,lags] = compute_cross_correlation(data_by_dir,reference, numDirections);
                    % 
                    % % Plot to check alignment with average
                    % 
                    % 
                    % plot(mean(aligned_data), 'LineWidth',2, 'color', CM(jj,:))
                    % 
                    % hold on
                    % legend;
                    
                    
                    % figure;
                    % for i = 1:8
                    %     plot(aligned_data(i,:),'b')
                    %     hold on
                    % end
                    % plot(mean(aligned_data),'k', 'LineWidth',3)
                    
                    %end
                    
                    %% Classify cells based if ON or ON-OFF DS cells - works for DS selective cells
                    % use average of aligned responsess to if it is ON or OFF cell.
                    
                    mov_window=5;
                    
                    pks_all = {};
                    locs_all = {};
                    cells_movmedian = [];
                    
                    for i_cell = 1: size(mean_aligned,1)
                        cell = mean_aligned(i_cell,:);
                        cell_moved = movmedian(cell,mov_window);
                        min_height = mean(cell_moved);
                        dist = 10; %retantion of bars is 2 sec for a 10 hz recording
                        [pks, locs] = findpeaks(cell_moved, 'MinPeakHeight', min_height, 'MinPeakDistance',dist);
                        
                        pks_all{i_cell,1} = pks;
                        locs_all{i_cell,1} = locs;
                    
                        cells_movmedian = [cells_movmedian; cell_moved];
                    
                    % %   figure for debugging purposes
                    %     h = figure;
                    %     plot(cell_moved,'b','Linewidth',2);
                    %     hold on
                    %     plot(locs,pks, '*r','MarkerSize',15)
                    %     yline(min_height, 'k')
                    %     hold off
                    % 
                    %     input("")
                    %     close(h)
                    
                    end
                    
                    %% Classification in ON and OFF
                    % OFF cells. Get indexes of ON and ON-OFF cells.
                    [on_idxs, on_off_idxs, off_idxs] = classify_cells(cells_movmedian, pks_all, locs_all, activity_aligned);
                    
                    %% Aligned every cell to a reference cell
                 if isempty(off_idxs)
                    on_off_activity = activity_aligned(on_off_idxs,:);
                    PDs_on_off = pref_directions(on_off_idxs,:);
                elseif isempty(on_off_idxs)
                    on_off_activity = activity_aligned(off_idxs,:);
                    PDs_on_off = pref_directions(off_idxs,:);
                else
                    on_off_activity = [activity_aligned(on_off_idxs,:); activity_aligned(off_idxs,:)];
                     PDs_on_off = [pref_directions(on_off_idxs,:); pref_directions(off_idxs,:)];
                end
                   
                    
                    % store mean variance of first 2 sec of activity (20 frames)
                    % this is not a perfect wat to do it, it takes a good cell with not high
                    % variance in noise to use it as a reference. 
                    
                    var_2_sec = zeros(size(on_off_activity,1),1);
                    for i_cell = 1:size(on_off_activity,1)
                    
                        activity = on_off_activity(i_cell,1:20);
                        activity(activity==0) = [];
                        var_cell = var(on_off_activity(i_cell,1:20));
                        var_2_sec(i_cell) = var_cell;
                    
                    end
                    
                    [~, idx_min] = min(var_2_sec);
                    
                    % % use as a reference cell with stronger peak responses
                    % diff_MaxMin = max(on_off_activity')- min(on_off_activity');
                    % [~, idx_max] = max(diff_MaxMin);
                    
                    on_off_by_dir_ref = reshape(on_off_activity(idx_min,:),[], 8)';
                    idx_pref_dir_ref = find(dsi.angles==PDs_on_off(idx_min,:)); % find index of preferred dir
                    reference_response = on_off_by_dir_ref(idx_pref_dir_ref,:);
                    
                    data_pref = []; 
                    for i_cell = 1: size(on_off_activity,1)
                    
                        on_off_by_dir = reshape(on_off_activity(i_cell,:),[], 8)';
                        idx_pref_dir = find(dsi.angles==PDs_on_off(i_cell,:)); % find index of preferred dir 
                        data_pref = [data_pref;  on_off_by_dir(idx_pref_dir,:)];    
                    end
                    
                    [aligned_data_on_off,lags_on_off] = compute_cross_correlation(data_pref,reference_response, size(data_pref,1));
                    
                    %figure to check alignment - debugging
%                     figure;
%                     imagesc(aligned_data_on_off)
%                     colormap(redblue)
%                     title('Aligned preferred responses with cross correlation')
%                     xlabel('frames')
%                     ylabel('neuron')
                    
                    %% Align all data based on cross correlation 
                    % align all directions with cross correlation shifts
                    
                    all_on_off_data_aligned = [];
                    
                    for i_cell = 1:size(on_off_activity,1)
                    
                        on_off_by_dir = reshape(on_off_activity(i_cell,:),[], 8)';
                        bestLag = lags_on_off(i_cell);
                    
                        aligned_data = zeros(size(on_off_by_dir));    
                        
                        for dir_i = 1: numDirections 
                              current_dir = on_off_by_dir(dir_i,:);
                              if bestLag < 0
                                    % Shift right
                                    aligned_data(dir_i, :) = [zeros(1, abs(bestLag)) current_dir(1, 1:end-abs(bestLag))];
                                else
                                    % Shift left
                                    aligned_data(dir_i, :) = [current_dir(1, abs(bestLag)+1:end) zeros(1, abs(bestLag))];
                              end
                        end
                       all_on_off_data_aligned = [all_on_off_data_aligned; (reshape(aligned_data',[],1))'];
                    
                    end
                    
                    % figure;
                    % imagesc(all_on_off_data_aligned)
                    % colormap(redblue)
                    % title('Average Responses of DS cells aligned with cross correlation')
                    % xlabel('frames')
                    % ylabel('neurons id')

                    % For ds cells calculation of ON-OFF index. This index is computed on the
                    % preferred direction and peaks obtained on the preffered direction.
                    
                    
                    %compute average of aligned data
                    avg_aligned = mean(all_on_off_data_aligned);
                    
                    %peaks detection o aligned average
                    avg_aligned_mov = movmedian(avg_aligned,4);
                    [pks_avg, locs_avg] = findpeaks(avg_aligned_mov, 'MinPeakHeight', mean(avg_aligned), 'MinPeakDistance',15);
                    
                    %display detected peaks
                    figure;
                    plot(avg_aligned_mov, 'k', 'LineWidth',2)
                    hold on
                    plot(locs_avg, pks_avg, 'ro')
                    yline(mean(avg_aligned))
                    title('Display selected peaks used for computing ON OFF idx for DS cells')
                    xlabel('frames')
                    ylabel('dF/F')
%                     
                    %% Compute the OOi by taking 200 ms  - aka 2 frames before the detected
                    % first peak and 2 frames after the detected second peak
                    % is it similar as computed on chirp??? Check that and finish the function
                    % for chirps.
                    
                    if size(locs_avg,2) == 16
                    
                    locs_pks_on = [];
                    locs_pks_off = [];
                    
                    % get on locs of idxs
                    for idx = locs_avg(1:2:end) % odd idxs
                        indices = (idx-2):(idx+2);
                        locs_pks_on = [locs_pks_on, indices];
                    end
                    
                    % get off locs of idxs
                    for idx = locs_avg(2:2:end) % even idx
                         indices = (idx-2):(idx+2);
                        locs_pks_off = [locs_pks_off, indices];
                    end
                    
                    resp_On = all_on_off_data_aligned(:,locs_pks_on);
                    resp_Off = all_on_off_data_aligned(:,locs_pks_off);
                    
                    ooi = (mean(resp_On,2) - mean(resp_Off,2)) ./ (mean(resp_On,2) + mean(resp_Off,2));
                    
%                     else
%                     disp('Error, considered idxs are more than actual supposed responses, check defitions of peaks')
                   end
% %                     
% %                     % display as histogram
%                     bin_wdth = 0.04;
%                     
%                     figure() 
%                     h1 = histogram(ooi,'FaceAlpha',0.1, 'FaceColor','k')
%                     h1.Normalization = 'probability';
%                     h1.BinWidth = bin_wdth;
%                     
%                     title('Histogram of ooi for ds cells')
%                     xlabel('ooi')
%                     ylabel('pdf')
%                     
%                     %% Some extra plots
%                     % plot 5 cells with lower and higher ooi
%                     [ooi_sorted, ooi_idsx_sort] = sort(ooi,'descend');
%                     idxs_best_on = ooi_idsx_sort(1:5,1);
%                     idxs_best_off = ooi_idsx_sort(end-4:end,1);
%                     
%                     figure;
%                     tiledlayout('flow')
%                     for ii = 1:5
%                     idx = idxs_best_on(ii);
%                     nexttile
%                     plot(all_on_off_data_aligned(idx,:), 'k', "LineWidth",2)
%                     xlabel('frames')
%                     ylabel('dF/F')
%                     title(['Best 5 cells for ON activity'])
%                     end
%                     
%                     
%                     figure;
%                     tiledlayout('flow')
%                     for ii = 1:5
%                     idx = idxs_best_off(ii);
%                     nexttile
%                     plot(all_on_off_data_aligned(idx,:), 'k', "LineWidth",2)
%                     xlabel('frames')
%                     ylabel('dF/F')
%                     title(['Best 5 cells for OFF activity'])
%                     end
                    
                    
                    
                    %% Save data
                    
                    aligned_ds = struct();
                    
                    aligned_ds.on_idxs = on_idxs;
                    aligned_ds.on_off_idxs = on_off_idxs;
                    aligned_ds.off_idxs = off_idxs;
                    aligned_ds.aligned_average_responses_on_off = all_on_off_data_aligned;  
%                     aligned_ds.ooi = ooi;
                    
                    % save it in the dsi variable.
                    dsi.aligned_ds = aligned_ds;
                    
                    save(fullfile(dsi_path,file_name) , 'dsi','-v7.3')
                    
        

              end
         end
     end
end

