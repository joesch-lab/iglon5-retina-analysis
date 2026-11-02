function dataset = DataGathering(path, stim_types, force_resync)
%% Returns the responses for all stim in stim_types, properly chopped and formatted into arrays

addpath("./utils/"); %for regenerate_stim


%%Testing variables
% clc; clear; close all;

% path = '<RAW_DATA_ROOT>\20200122\20200122-170204';
% stim_types = ["checkers_walk"];
% stim_types = ["small_bars"];
% 
if nargin < 3
    force_resync = false;
end
if nargin < 2
    stim_types = "all";
end


%% Load traces and stim timing data from file
[~, dataset_id] = fileparts(path);

found = false;
ca_filepath = fullfile(path, 'chunked', 'suite2p', 'plane0', 'Fall.mat');
if exist(ca_filepath, 'file'); found = true; end
if ~found
    ca_filepath = fullfile(path, 'suite2p', 'plane0', 'Fall.mat'); % Try alternate location
    if exist(ca_filepath, 'file'); found = true; end
end
if ~found
    ca_filepath = fullfile(path, 'camera', 'suite2p', 'plane0', 'Fall.mat'); % Try alternate location
    if exist(ca_filepath, 'file'); found = true; end
end
if ~found
    ca_filepath = fullfile(path, 'suite2p', 'diameter-18__smooth_sigma-1__threshold_scaling-1.4', 'Fall.mat'); % Try alternate location
    if exist(ca_filepath, 'file'); found = true; end
end
if ~found
    fprintf("Error! Could not find traces in path: %s\n", path);
    return;
end

ca_traces = matfile(ca_filepath, 'Writable', true);
iscell = ca_traces.iscell;
iscell_flag = iscell(:,1);
keep = find(iscell_flag); %return only the ROIs that were classified as cells by suite2p
keep = true(size(iscell_flag)); %keep all ROIs and use response properties for quality control


iscell = ca_traces.iscell;  iscell = iscell(keep,:);
F = ca_traces.F;            F = F(keep, :);
Fneu = ca_traces.Fneu;      Fneu = Fneu(keep, :);
spks = ca_traces.spks;      spks = spks(keep, :);
stat = ca_traces.stat;      stat = stat(keep);
ops = ca_traces.ops;
mean_image = ops.meanImg;
max_image = ops.max_proj;
% clear ca_traces;



timing_filepath = fullfile(path, 'timing_data.mat');
if force_resync && exist(timing_filepath, 'file')
    fprintf("Backing up old timing for forced resync\n");
    movefile(timing_filepath, strcat(timing_filepath, '.bak')); %backup the old
end
if ~exist(timing_filepath, 'file')
    fprintf("Running SyncTiming now\n");
    SyncTimingDAQ(path);
end
load(timing_filepath, 'timing', 'cam_timestamps');
exposure_time = mean(diff(cam_timestamps));
% assert(numel(cam_timestamps) == size(F,2));
if ~(numel(cam_timestamps) == size(F,2))
    fprintf("WARNING: Number of cam frames not equal to detected frames in DAQ\n");
    fprintf("Timing will most likely be off\n");
    fprintf("DAQ cam frames = %d\n", numel(cam_timestamps));
    fprintf("tiff files = %d\n", size(F,2));
end


dataset.dataset_id = dataset_id;
dataset.path = path;
dataset.ops.xrange = ops.xrange;
dataset.ops.yrange = ops.yrange;
dataset.stat = stat;
dataset.centroids = extract_centroids(stat);
dataset.iscell = iscell;
dataset.mean_image = mean_image;
dataset.max_image = max_image;
dataset.timing = timing;
dataset.exp_data = get_exp_data(path);
dataset.exposure_time = milliseconds(exposure_time);
dataset.raw.cam_timestamps = cam_timestamps;


%% Plot stimuli endings on traces
f = figure;
imagesc(normalize(F, 2, 'range'));
colormap(summer);
start_frames = [timing.start_frame];
end_frames = [timing.end_frame];
for start_frame = start_frames
    xline(start_frame, 'g');
end
for end_frame = end_frames
    xline(end_frame, 'r');
end
title(dataset_id);

% % Daq file starts and ends (for debugging)
% daq_timings = [timing.daq];
% daq_start_frames = [daq_timings.start_frame];
% daq_end_frames = [daq_timings.end_frame];
% for start_frame = daq_start_frames
%     xline(start_frame, 'w');
% end
% for end_frame = daq_end_frames
%     xline(end_frame, 'k');
% end


%% extract dff
traces_list = whos(ca_traces);
traces_list = {traces_list.name};
% if any(strcmp('dff', traces_list))
%     fprintf("Found df/f in the .mat file\n");
%     dff = ca_traces.dff;        dff = dff(keep,:);
%     F0 = ca_traces.F0;          F0 = F0(keep,:);
% else
    fprintf("Calculating df/f for the entire experiment\n"); %calculate & store for all ROIs, return only iscell ROIs
    [dff,F0]=estimate_continuous_dff(cam_timestamps',ca_traces.F,ca_traces.Fneu,ops.neucoeff,ops.win_baseline,'prctile',8);
    ca_traces.dff = dff;        dff = dff(keep,:);
    ca_traces.F0 = F0;          F0 = F0(keep,:);
% end

clear ca_traces;
timeseries = ["F","spks","Fneu", "F0","dff"];
for ts = timeseries
    dataset.raw.(ts) = eval(ts);
end




%% Process each stimulii into neat matrices

stim_files = dir(fullfile(path, 'stimulii', 'stim_*.mat'));

out_num = 0;
for i = 1:numel(timing)
    if any(strcmp(timing(i).type, stim_types)) || any(strcmp("all", stim_types))
        % execute the loop (extract traces for this stim)
    else
        continue;
    end
    out_num = out_num + 1;
    
    start_frame = timing(i).start_frame;
    end_frame = timing(i).end_frame;
    stim_cam_timestamps = timing(i).cam_timestamps - timing(i).cam_timestamps(1);
%     ifi = mean(diff(stim_cam_timestamps)); %inter cam-frame interval
%     fake_timestamps = (stim_cam_timestamps(1)-ifi*1000):ifi:(stim_cam_timestamps(1)-ifi);
%     stim_cam_timestamps = [fake_timestamps'; stim_cam_timestamps];
    
    stim_file = stim_files(i);
    stim_data = load(fullfile(stim_file.folder, stim_file.name));
    stim_options = stim_data.options;
    responses(out_num).stim_data = stim_data;
    responses(out_num).type = timing(i).type;
    responses(out_num).cam_timestamps = cam_timestamps(start_frame:end_frame);

    
    if out_num == 1
        mapping = calculate_stim2cam_mapping(ops,stim_data);
        %         mapping = learn_stim2cam_mapping(centroids, rfs);
        dataset.cam2stim_mapping = mapping;
        dataset.stim_coords = cam2stim_coords(dataset.centroids, mapping);
    end
    clear stim_data;
    
    switch timing(i).type
        case {'checkers', 'moving_dots'} %responses are neuron*time
            for ts = timeseries
                responses(out_num).(ts) = eval(sprintf("%s(:, start_frame:end_frame)", ts));
            end
            responses(out_num).stim_num = i;
            if isfield(responses(out_num).stim_data, 'stim')
                responses(out_num).stim = responses(out_num).stim_data.stim;
            
            else
                try
                    responses(out_num).stim = regenerate_stimulus(responses(out_num).stim_data); %needs ptb, won't work on cluster!
                catch ME
                    fprintf("Couldn't regenerate stimulus pattern for stim %d\n", i);
                    fprintf("%s\n", ME.message);
                end
            end
        case 'movie_streaming' % responses are neuron*time, no PTB regeneration
            for ts = timeseries
                responses(out_num).(ts) = eval(sprintf("%s(:, start_frame:end_frame)", ts));
            end
            responses(out_num).stim_num = i;
        case 'spontaneous'
            responses(out_num) = [];
        case {'full_field_flash', 'green_blue'} %responses are neuron*trial*time
            stim_start_times = (0:stim_options.trials-1)*(seconds(stim_options.stimulus_trial_t)+seconds(stim_options.wait_intertrial));
            trial_frame_count = seconds(stim_options.stimulus_trial_t)/milliseconds(round(dataset.exposure_time));
            for trial = 1:stim_options.trials
                idx = find((stim_cam_timestamps >= stim_start_times(trial)));
                trial_start_frame = (start_frame - 1) + idx(1);                
                trial_indices{trial} = trial_start_frame:(trial_start_frame+trial_frame_count-1);
            end

            max_length = max(cellfun(@size, trial_indices, num2cell(2*ones(size(trial_indices))))); %get length of longest trial
          
            for ts = timeseries
                responses(out_num).(ts) = zeros(size(F,1), stim_options.trials, max_length);
            end
            for trial = 1:stim_options.trials
                for ts = timeseries
                    %   for example: responses{j}.F(:,trial,:) = F(:, trial_indices{trial}(1:min_length));
                    responses(out_num).(ts)(:,trial,:) = eval(sprintf("%s(:, trial_indices{trial})", ts));
                end
            end
        case {'big_bart'} %responses are neuron*trial*angles*time, aligned wrt bar crossing of each neuron
            angle_indices = 1 + stim_options.specParams.angle ./ stim_options.specParams.angle_interval;
            responses(out_num).keep_pre_onset = seconds(2);
            responses(out_num).keep_post_offset = seconds(2);
            fprintf("Aligning big bar responses\n");
            subtrial_indices = align_bar_responses(responses(out_num),dataset.stim_coords);
            max_length = numel(subtrial_indices{1,1}); %get length of each trial
            for ts = timeseries
                responses(out_num).(ts) = zeros(size(F,1), size(angle_indices, 1), size(angle_indices,2), max_length); %neuron*trial*angles*time
            end
            for ts = timeseries
                for subtrial = 1:(stim_options.trials*stim_options.subtrials)
                    trial = ceil(subtrial/stim_options.subtrials);
                    trial_subtrial = subtrial - (trial-1)*stim_options.subtrials;
                    stim_angle = angle_indices(trial, trial_subtrial);
                    for neuron = 1:size(dff, 1)                        
                        responses(out_num).(ts)(:,trial,stim_angle,:) = eval(sprintf("%s(:,start_frame+subtrial_indices{neuron,subtrial})",ts));
                    end
                end
            end
            

        case {'small_bars', 'big_bar', 'big_bar_noisy'} %responses are neuron*trial*angles*time
            
            clearvars subtrial_indices;

            if ~isfield(stim_options.specParams, 'initialPause'); stim_options.specParams.initialPause = 0; end
            angle_indices = 1 + stim_options.specParams.angle ./ stim_options.specParams.angle_interval;
            for subtrial = 1:(stim_options.trials*stim_options.subtrials)
                subtrial_start_time = (subtrial - 1)*seconds(stim_options.stimulus_trial_t + stim_options.wait_intertrial);
                subtrial_end_time = subtrial_start_time + seconds(stim_options.stimulus_trial_t); %add wait_intertrial if you also want the grey screen response         
                subtrial_indices{subtrial} = (start_frame - 1) + find((stim_cam_timestamps >= subtrial_start_time) & (stim_cam_timestamps <= subtrial_end_time));
%                 subtrial_indices{subtrial} = subtrial_indices{subtrial} - seconds(stim_options.wait_intertrial)/ifi;
            end
            
            min_length = min(cellfun(@size, subtrial_indices, num2cell(ones(size(subtrial_indices)))), [], 'all');
            
            %             Plot the subtrial boundaries on the combined responses image
                                    elem_at = @(A, i) A(i);
                                    subtrial_starts = cellfun(elem_at, subtrial_indices, num2cell(ones(size(subtrial_indices))));
                                    subtrial_ends = cellfun(elem_at, subtrial_indices, num2cell(min_length*ones(size(subtrial_indices))));
                                    for subtrial_end = subtrial_ends; xline(subtrial_end, 'r:'); end
                                    for subtrial_start = subtrial_starts; xline(subtrial_start, 'g:'); end
            
            for ts = timeseries
                responses(out_num).(ts) = zeros(size(F,1), size(angle_indices, 1), size(angle_indices,2), min_length); %neuron*trial*angles*time
            end
            %             responses(out_num).cam_timestamps = zeros(size(angle_indices, 1), size(angle_indices,2), min_length); %neuron*trial*angles*time
            for subtrial = 1:(stim_options.trials*stim_options.subtrials)
                trial = ceil(subtrial/stim_options.subtrials);
                trial_subtrial = subtrial - (trial-1)*stim_options.subtrials;
                stim_angle = angle_indices(trial, trial_subtrial);
                for ts = timeseries
                    responses(out_num).(ts)(:,trial,stim_angle,:) = eval(sprintf("%s(:,subtrial_indices{subtrial}(1:min_length))",ts));
                end
            end
            
          case {'grating','motion_clouds'} %responses are neuron*trial*angles*time
            %NOTE that for stimuli with initial pause, the time with the pause is also included in
            %response, to be able to use that for OS or as baseline
            
            
            % NOTE:
%             There is still the need to add the stimulus intertrial 
%             
%             shift_manual = 1*ops.fs;
%                    
            
            if ~isfield(stim_options.specParams, 'initialPause'); stim_options.specParams.initialPause = 0; end
            angle_indices = 1 + stim_options.specParams.angle ./ stim_options.specParams.angle_interval;
            for subtrial = 1:(stim_options.trials*stim_options.subtrials)

                
                subtrial_start_time = (subtrial - 1)*seconds(stim_options.stimulus_trial_t + stim_options.wait_intertrial); %-seconds(stim_options.wait_intertrial);
%                 if subtrial ~= 1
%                      subtrial_start_time = subtrial_start_time; %+ seconds(0.25);  % HARD CODED way to solve the problem;  
%                 end
%                 
                subtrial_end_time = subtrial_start_time + seconds(stim_options.stimulus_trial_t+ stim_options.wait_intertrial);
                subtrial_indices{subtrial} = (start_frame - 1) + find((stim_cam_timestamps >= subtrial_start_time) & (stim_cam_timestamps <= subtrial_end_time));  
              %  subtrial_indices{subtrial} =  subtrial_indices{subtrial} - (stim_options.wait_intertrial*ops.fs); %+ shift_manual; % HARD CODED way to solve the problem; 
            end
            
            min_length = min(cellfun(@size, subtrial_indices, num2cell(ones(size(subtrial_indices)))), [], 'all');
            
            
            %             Plot the subtrial boundaries on the combined responses image
                                    
                                    elem_at = @(A, i) A(i);
                                    subtrial_starts = cellfun(elem_at, subtrial_indices, num2cell(ones(size(subtrial_indices))));
                                    subtrial_ends = cellfun(elem_at, subtrial_indices, num2cell(min_length*ones(size(subtrial_indices))));
                                    for subtrial_end = subtrial_ends; xline(subtrial_end, 'r:', 'Linewidth',2); end
                                    for subtrial_start = subtrial_starts; xline(subtrial_start, 'g:', 'Linewidth',2); end
            
            for ts = timeseries
                responses(out_num).(ts) = zeros(size(F,1), size(angle_indices, 1), size(angle_indices,2), min_length); %neuron*trial*angles*time
            end
            %             responses(out_num).cam_timestamps = zeros(size(angle_indices, 1), size(angle_indices,2), min_length); %neuron*trial*angles*time
            for subtrial = 1:(stim_options.trials*stim_options.subtrials)
                trial = ceil(subtrial/stim_options.subtrials);
                trial_subtrial = subtrial - (trial-1)*stim_options.subtrials;
                stim_angle = angle_indices(trial, trial_subtrial);
                for ts = timeseries
                    responses(out_num).(ts)(:,trial,stim_angle,:) = eval(sprintf("%s(:,subtrial_indices{subtrial}(1:min_length))",ts));
                end
                
            end
            
        case {'checkers_walk', 'image_walk'} %responses are neuron*trial*angles*speed*time
            angle_indices = 1 + stim_options.specParams.angle ./ stim_options.specParams.angle_interval;
            speeds = stim_options.specParams.speeds;
            speeds_cat = stim_options.specParams.possible_speeds;
            for subtrial = 1:(stim_options.trials*stim_options.subtrials)
                subtrial_start_time = (subtrial - 1)*seconds(stim_options.stimulus_trial_t + stim_options.wait_intertrial);
                subtrial_end_time = subtrial_start_time + seconds(stim_options.stimulus_trial_t);
                subtrial_indices{subtrial} = (start_frame - 1) + find((stim_cam_timestamps >= subtrial_start_time) & (stim_cam_timestamps <= subtrial_end_time));
            end
            
            min_length = min(cellfun(@size, subtrial_indices, num2cell(ones(size(subtrial_indices)))), [], 'all');
            %             %             Plot the subtrial boundaries on the combined responses image
            %                         elem_at = @(A, i) A(i);
            %                         subtrial_starts = cellfun(elem_at, subtrial_indices, num2cell(ones(size(subtrial_indices))));
            %                         subtrial_ends = cellfun(elem_at, subtrial_indices, num2cell(min_length*ones(size(subtrial_indices))));
            %                         for subtrial_end = subtrial_ends; xline(subtrial_end, 'r:'); end
            %                         for subtrial_start = subtrial_starts; xline(subtrial_start, 'g:'); end
            %
            for ts = timeseries
                responses(out_num).(ts) = zeros(size(F,1), size(angle_indices, 1), size(angle_indices,2)/size(speeds_cat,2), size(speeds_cat,2), min_length); %neuron*trial*angles*time
            end
            %             responses(out_num).cam_timestamps = zeros(size(angle_indices, 1), size(angle_indices,2), min_length); %neuron*trial*angles*time
            for subtrial = 1:(stim_options.trials*stim_options.subtrials)
                trial = ceil(subtrial/stim_options.subtrials);
                trial_subtrial = subtrial - (trial-1)*stim_options.subtrials;
                stim_angle = angle_indices(trial, trial_subtrial);
                stim_speed = speeds(trial, trial_subtrial);
                stim_speed_num = find(stim_speed == speeds_cat);
                for ts = timeseries
                    responses(out_num).(ts)(:,trial,stim_angle,stim_speed_num,:) = eval(sprintf("%s(:,subtrial_indices{subtrial}(1:min_length))",ts));
                end
                %                 responses(out_num).cam_timestamps(trial,stim_angle,:) = cam_timestamps(subtrial_indices{subtrial}(1:min_length));
            end
            
    end
end


%% Combine the spontaneous stims for green blue flashes (legacy stimulus)
if any(strcmp('green_blue_old', stim_types))|| any(strcmp("all", stim_types)) % responses are neuron*trial*time
    stims = find(strcmp({timing.type}, 'spontaneous'));
    
    if numel(stims) > 1
        out_num = out_num + 1;
        
        responses(out_num).type = 'green_blue_old';
        
        trial_index = 0;
        for j = 2:numel(stims)
            i = stims(j);
            stim_file = dir(fullfile(path, 'stimulii', sprintf('stim_%03d_*', i)));
            stim_data = load(fullfile(stim_file.folder, stim_file.name));
            stim_options(i) = stim_data.options;
            %         responses(out_num).stim_data = loaded;
            clear loaded;
            
            if strcmp(stim_options(i).addnote, 'green fullscreen')
                trial_index = trial_index + 1;
                trial_start(trial_index) = timing(i).cam_timestamps(1) - seconds(2);
            elseif strcmp(stim_options(i).addnote, 'blue fullscreen')
                trial_end(trial_index) = timing(i).cam_timestamps(end) + seconds(2);
            end
        end
        
        trials = numel(trial_start);
        for trial = 1:trials
            trial_indices{trial} = find((cam_timestamps >= trial_start(trial))&(cam_timestamps <= trial_end(trial)));
        end
        min_length = min(cellfun(@size, trial_indices, num2cell(ones(size(trial_indices))))); %get length of shortest trial
        for ts = timeseries %initialize
            responses(out_num).(ts) = zeros(size(F,1), trials, min_length);
        end
        for trial = 1:trials
            for ts = timeseries
                responses(out_num).(ts)(:,trial,:) = eval(sprintf("%s(:, trial_indices{trial}(1:min_length))", ts)); %neuron*trial*time
            end
        end
        stim_form = zeros(trials, min_length, 3);
        for trial = 1:trials
            green_stim = 2*trial + 1;
            blue_stim = 2*trial + 2;
            green_indices = (timing(green_stim).start_frame:timing(green_stim).end_frame) - trial_indices{trial}(1);
            blue_indices = (timing(blue_stim).start_frame:timing(blue_stim).end_frame) - trial_indices{trial}(1);
            
            stim_form(trial,green_indices,:) = permute(repmat(stim_options(green_stim).maxintensity, [1 1 numel(green_indices)]), [1 3 2]);
            stim_form(trial,blue_indices,:) = permute(repmat(stim_options(blue_stim).maxintensity, [1 1 numel(green_indices)]), [1 3 2]);
        end
        responses(out_num).stim_form = stim_form;
    end
end

dataset.responses = responses;
end



%% HELPER FUNCTIONS

function exp_data = get_exp_data(path)
filename = fullfile(path, 'exp_data.txt');
fid = fopen(filename, 'r');
tline = fgetl(fid);
lines = [string(tline)];
while ischar(tline)
    tline = fgetl(fid);
    lines = [lines string(tline)];
end
fclose(fid);
[~, exp_data.dataset_id] = fileparts(lines(1));
exp_data.animal_id = lines(2);
exp_data.retina = lines(3);
exp_data.comments = lines(4);
exp_data.strain = lines(5);
exp_data.motors = str2double(lines(6:8));
exp_data.raw = lines;
end

%returns centroids as a list of x,y coords
function centroids = extract_centroids(stat)
tempcell = cell(1,numel(stat));
tempcell(:) = {'med'};
t = cellfun(@getfield, stat, tempcell, 'UniformOutput', false);
t = cell2mat(t);
centroids = [t(2:2:end); t(1:2:end)]';
end

function stim_coords = cam2stim_coords(centroids, mapping)
scale = mapping.scale;
shiftX = mapping.shiftX;
shiftY = mapping.shiftY;
stim_coords = zeros(size(centroids));
stim_coords(:,1) = centroids(:,1)*scale + shiftX;
stim_coords(:,2) = centroids(:,2)*scale + shiftY;
end

%converts positions of cells from camera space to stimulus space
%centroid inputs are in camera pixel units
%stim outputs are in stim pixel units
function mapping = calculate_stim2cam_mapping(s2p_ops, stim_data)
stimScale = 2.5; %um per pixel
camScale = 1.1; %um per pixel
% scaleX = cam_um_per_pixel/stim_um_per_pixel;
% scaleY = scaleX;
stimShiftX = double(stim_data.texRect(3)/2);
stimShiftY = double(stim_data.texRect(4)/2);
camShiftX = double(s2p_ops.Lxc/2);
camShiftY = double(s2p_ops.Lyc/2);

mapping.scale = -camScale/stimScale;
mapping.shiftX = -mapping.scale*camShiftX + stimShiftX; %Magic numbers that correct alignment error (30-40um) for recent datasets
mapping.shiftY = -mapping.scale*camShiftY + stimShiftY;

end

%Learn the mapping by regressing on the rf positions of a few good cells
%TODO: integrate if rfs already exist in dataset
%S.t. stimX = scale * centroidX + shiftX ... visavis Y
function mapping = learn_stim2cam_mapping(centroids, rfs)
x_fit = fitlm(centroids(:,1), rfs(:,1));
y_fit = fitlm(centroids(:,2), rfs(:,2));
stimScale = 2.5; %um per pixel
camScale = 1.1; %um per pixel
mapping.scale = -camScale/stimScale;
mapping.shiftX = x_fit.Coefficients(1,1);
mapping.shiftY = y_fit.Coefficients(1,1);
end



function subtrial_indices = align_bar_responses(responses,stim_coords)
stim_data = responses.stim_data;
cam_timestamps = responses.cam_timestamps - min(responses.cam_timestamps, [], 'all');
options = stim_data.options;

bar_width = options.specParams.bar_width;
bar_length = options.specParams.bar_length;
scaling = 10;
preangle = 0:options.specParams.angle_interval:360-options.specParams.angle_interval;
shiftperframe = options.specParams.speed * stim_data.ifi;

texRect = stim_data.texRect;
texRect_size=[texRect(3)-texRect(1) texRect(4)-texRect(2)];

keep_pre_onset = responses.keep_pre_onset;
keep_post_offset = responses.keep_post_offset;

for n = 1:size(stim_coords,1)
    %First, calculate the stim frame (within each trial) that corresponds to onset
    %and offset of bar crossing
    %%% NOTES:
    % Let direction of movement of bar be theta. Consider the bar to be a straight line passing through the initial
    % center_point (x_0,y_0) with slope tan(90-theta).
    % Below formula calculates the perpendicular distance of point x,y from the
    % initial line. And then uses the speed to get times of crossing.
    x = stim_coords(n,1); y = stim_coords(n,2);
    for i = 1:numel(preangle)
        disp_angle = preangle(i);
        theta = deg2rad(disp_angle);
        [x_0, y_0] = RectCenter(texRect);
        x_0 = x_0 -(0.5*texRect_size(1)+bar_width)*cos(theta);
        y_0 = y_0 -(0.5*texRect_size(2)+bar_width)*sin(theta);
        dist_to_neuron = abs((x_0-x)*cos(theta) - (y-y_0)*sin(theta));
        dist_to_neuron = dist_to_neuron - bar_width/2;
        trial_frames_to_onset(i) = ceil(dist_to_neuron/shiftperframe);
        trial_frames_to_offset(i) = floor((dist_to_neuron+bar_width)/shiftperframe);
    end
    
    angle_indices = 1 + options.specParams.angle ./ options.specParams.angle_interval;
    stim_frame_timestamps = seconds(stim_data.Frameinfo.frametime - stim_data.Frameinfo.frametime(1));
    
    %Next, calculate the times after stimulus start that corresponded
    %to onset and offset for each trial
    for subtrial = 1:(options.trials*options.subtrials)
        trial = ceil(subtrial/options.subtrials);
        trial_subtrial = subtrial - (trial-1)*options.subtrials;
        subtrial_angle_i = angle_indices(trial, trial_subtrial);
        
        subtrial_start_time = (subtrial - 1)*seconds(options.stimulus_trial_t + options.wait_intertrial);
        subtrial_start_frame = find(stim_frame_timestamps >= subtrial_start_time);
        subtrial_onset_frame = subtrial_start_frame(1)-1 + trial_frames_to_onset(subtrial_angle_i);
        subtrial_offset_frame = subtrial_start_frame(1)-1 + trial_frames_to_offset(subtrial_angle_i);
        subtrial_onset_time(subtrial) = stim_frame_timestamps(subtrial_onset_frame);
        subtrial_offset_time(subtrial) = stim_frame_timestamps(subtrial_offset_frame);
    end
    
    %Finally, find the cam frames that correspond to these times
    for subtrial = 1:(options.trials*options.subtrials)
        trial = ceil(subtrial/options.subtrials);
        trial_subtrial = subtrial - (trial-1)*options.subtrials;
        subtrial_angle_i = angle_indices(trial, trial_subtrial);
        %     trial_cam_timestamps = squeeze(cam_timestamps(trial, subtrial_angle_i, :));
        a = cam_timestamps >= subtrial_onset_time(subtrial) - keep_pre_onset;
        b = cam_timestamps <= subtrial_offset_time(subtrial) + keep_post_offset;
        subtrial_indices{n, subtrial} = find(a & b);
    end
end

%Hacky fix to solve issue with some trials being 1 frame shorter than
%others
max_length = max(cellfun(@size, subtrial_indices, num2cell(ones(size(subtrial_indices))))); %get length of longest trial
for n = 1:size(subtrial_indices,1)
    for i = 1:size(subtrial_indices,2)
        idx = subtrial_indices{n,i};
        if numel(idx) < max_length
            for j = numel(idx)+1:max_length
                subtrial_indices{n, i} = [subtrial_indices{n,i}; subtrial_indices{n,i}(end)+1];
            end
        end
    end
end


% timeseries = ["F","spks","Fneu", "F0","dff"];
% for ts = timeseries
%     aligned_responses.(ts) = zeros(1, size(angle_indices, 1), size(angle_indices,2), max_length); %neuron*trial*angles*time
% end
% for subtrial = 1:(options.trials*options.subtrials)
%     trial = ceil(subtrial/options.subtrials);
%     trial_subtrial = subtrial - (trial-1)*options.subtrials;
%     subtrial_angle_i = angle_indices(trial, trial_subtrial);
%     for ts = timeseries
%         aligned_responses.(ts)(1, trial, subtrial_angle_i, :) = responses.(ts)(neuron, trial, subtrial_angle_i,subtrial_indices{subtrial});
%     end
% end
end

%% Author: Anton Sumser
% Shared: 29/10/19
function [dFF,Ca_baseline] = estimate_continuous_dff(TimeCa,Ca_F,Ca_F_neuropil,neuropil_factor,window,varargin)
d = seconds(diff(TimeCa(1,:)));
window = ceil(window/mean(d));
window = -window:window;

Ca_Fc = Ca_F-Ca_F_neuropil*neuropil_factor;
Ca_baseline = zeros(size(Ca_F),'single');


for t = 1:size(Ca_F,2)
    cwin = window+t; %sliding window
    cwin(cwin<1 | cwin>size(Ca_F,2)) = [];
    switch varargin{1}
        case 'min'
            Ca_baseline(:,t) = min(Ca_Fc(:,cwin),[],2);
        case 'mean'
            Ca_baseline(:,t) = mean(Ca_Fc(:,cwin),2);
        case 'prctile'
            Ca_baseline(:,t) = prctile(Ca_Fc(:,cwin),varargin{2},2);
        otherwise
            error('unknown windowing function')
    end
end

dFF = Ca_Fc-Ca_baseline;
dFF = dFF./median(dFF,2);
end















