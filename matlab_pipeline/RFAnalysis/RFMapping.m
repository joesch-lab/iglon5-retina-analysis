function rf = RFMapping(responses, filter_opt)

filter_opt.defaults = nargin < 2;

%% LOAD traces

F = responses.F;
S = responses.spks;
F0 = responses.Fneu;
dff = responses.dff;
cam_times = responses.cam_timestamps;
cam_times = seconds(cam_times - cam_times(1));




%% LOAD STIMULUS

fprintf('RF-Mapping -> Recreating stimulus..\n');
stim_options = responses.stim_data;
stim = responses.stim;
% stim = regenerate_checker_pattern(stim_options); %stim.pattern is X*Y*channel*Frames
% stim.pattern = gpuArray(stim.pattern);

%% SET filter_opt params

if ~isfield(filter_opt, 'n')
    n = size(S, 1);             %number of neruons
else
    n = filter_opt.n;
    % neurons = randsample(size(S,1),n)'; %doesnt work with parfor
end

if ~isfield(filter_opt, 'cropped') %Whether returned RFs are crops around center
    filter_opt.cropped = false;
end

if ~isfield(filter_opt, 'stimfracs') %only use the first stimfrac portion of the stimulus
    filter_opt.stimfracs = 1;
end
filter_opt.rf_times = stim_options.options.stimulus_trial_t*filter_opt.stimfracs;

if ~isfield(filter_opt, 'channels')
    if stim.opt.specParams.independentColors
        channels = stim.opt.color_ch;
    else
        channels = [3];
    end
else
    channels = filter_opt.channels;
end
if isfield(stim.opt.specParams, 'random_move') && stim.opt.specParams.random_move
    stim_size = stim.opt.specParams.checker_pxsize/stim.opt.specParams.move_size_ratio;
    filter_opt.move_ratio = stim.opt.specParams.move_size_ratio;
else
    stim_size = stim.opt.specParams.checker_pxsize;
end
if ~isfield(stim.opt, 'stim_um_per_px')
    stim.opt.stim_um_per_px = 2.5;
end
rf_um_per_px = stim_size * stim.opt.stim_um_per_px; %size of each pattern pixel in um;
if ~isfield(filter_opt, 'rf_len_um')
    rf_len_um = 800; % width of returned cropped RF, in um;
else
    rf_len_um = filter_opt.rf_len_um;
end
rf_size = ceil(rf_len_um / rf_um_per_px);
if mod(rf_size,2) == 0; rf_size = rf_size + 1; end
filter_opt.px_size = rf_um_per_px;
filter_opt.channels = channels;

if ~isfield(filter_opt, 'latencies')
    filter_opt.latencies = -0.500:0.025:1;
end


if ~isfield(filter_opt, 'response_type')
    filter_opt.response_type = 'dff'; %use dff as response by default
end

if strcmp(filter_opt.response_type, 'dff')
    sel_response = normalize(dff, 'range');
elseif strcmp(filter_opt.response_type, 'spks')
    sel_response = normalize(S, 'range');
end

if isfield(filter_opt, 'random_sample') && filter_opt.random_sample
    filter_opt.sample_neurons = randsample(size(sel_response, 1), n);
    response = sel_response(filter_opt.sample_neurons,:);
else
    response = sel_response(1:n, :);
end
filter_opt.response = response;
 

%% Initialize the receptive fields to 0

if filter_opt.cropped
    filter_opt.rf_len_um = rf_len_um;
    filter_opt.rf_size = rf_size;
    filter = zeros(n, rf_size, rf_size, numel(channels), numel(filter_opt.latencies), 'single'); %neuron*x*y*channel*latency
else
    filter = zeros(n, stim.height, stim.width, numel(channels), numel(filter_opt.latencies), 'single');
end
%filter_shuffled = filter;
rf_pos = zeros(n,3);






fprintf("Final filter_opt:");
filter_opt

%% Generate RF for a subset of neurons

nRows = size(response, 1);
%response_shuffled = response;
%for i = 1:nRows
%    response_shuffled(i,:) = response(i,randperm(size(response, 2))); %Different permutation for every neuron
%end

%IMPORTANT: aligning of stim and response positions is in this fn
rp = precompute_respose_pos(stim, filter_opt, cam_times);
sp = precompute_stimulus_pos(stim, filter_opt, cam_times);


% Pseudocode:
% 1. Initialize filters to 0, filter for every neuron is 3D (x*y*latencies)
% 2. for every checker pattern (lets say, at time t0)
%    3. for every latency (say dt)
%        4. multiply(weight) all channels of the checker at time t0 by the neuron response at time t0+dt
%        5. add this weighted stimulus to the filter at latency dt
% 6. Save a crop of the RF, and coordinates of this crop

% response = normalize(dff, 2);

numlat = numel(filter_opt.latencies);
parfor i = 1:n %parallel processing
    %     neuron = neurons(i);
    tic;
    fprintf("Mapping RF for neuron %d\n", i);
    filter_n = zeros(stim.height, stim.width, stim.channels, numel(filter_opt.latencies), 'single'); %neuron*x*y*channel*latency
%     filter_shuffled_n = filter_n;
    
    for response_pos = 1:size(response,2)
        for filter_pos = 1:numlat
            %             response_pos = rp(flipnumber, filter_pos);
            flipnumber = sp(response_pos, filter_pos);
            if isnan(flipnumber); continue; end
            stimulus = single(stim.pattern(:,:,:,flipnumber));
            stimulus = reshape(stimulus, size(stimulus, 1), size(stimulus,2), size(stimulus, 3));
            
            weight = response(i, response_pos);
            weighted_stim = stimulus*weight;
            filter_n(:,:,:,filter_pos) = filter_n(:,:,:,filter_pos) + weighted_stim;
            
            
%             weight = response_shuffled(i, response_pos);
%             weighted_stim = stimulus*weight;
%             filter_shuffled_n(:,:,:,filter_pos) = filter_shuffled_n(:,:,:,filter_pos) + weighted_stim;
        end
    end
    filter_n = filter_n(:,:,channels,:);
%     filter_shuffled_n = filter_shuffled_n(:,:,channels,:);
    if filter_opt.cropped
        [cropped_filter, rf_pos_n] = crop_filter(filter_n, rf_size);
        filter(i,:,:,:,:) = reshape(cropped_filter, [1, size(cropped_filter)]);
        rf_pos(i,:) = rf_pos_n;
%        [cropped_filter_shuffled, ~] = crop_filter(filter_shuffled_n, rf_size);
%         filter_shuffled(i,:,:,:,:) = reshape(cropped_filter_shuffled, [1, size(cropped_filter_shuffled)]);
        
    else
        filter(i,:,:,:,:) = reshape(filter_n, [1, size(filter_n)]);
%         filter_shuffled(i,:,:,:,:) = reshape(filter_shuffled_n, [1, size(filter_n)]);
    end
    toc;
end
% delete(gcp('nocreate')); %end parallel processing


rf.filter = filter;
%rf.filter_shuffled = filter_shuffled;
rf.filter_opt = filter_opt;
if filter_opt.cropped; rf.rf_pos = rf_pos; end




%% calculate BG
response(1,:) = ones(1, size(sel_response, 2)); %bg_lum
response(2,:) = mean(sel_response, 1);          %bg_mean
rf.filter_opt.bg_response = response(1:2,:);

filter = zeros(n, stim.height, stim.width, numel(channels), numel(filter_opt.latencies), 'single');


parfor i = 1:2
    fprintf("Mapping RF for background trace %d\n", i);
    filter_n = zeros(stim.height, stim.width, stim.channels, numel(filter_opt.latencies), 'single'); %neuron*x*y*channel*latency
    
    for response_pos = 1:size(response,2)
        for filter_pos = 1:numlat            
            flipnumber = sp(response_pos, filter_pos);            
            if isnan(flipnumber); continue; end
            
            stimulus = single(stim.pattern(:,:,:,flipnumber));
            stimulus = reshape(stimulus, size(stimulus, 1), size(stimulus,2), size(stimulus, 3));
            
            weight = response(i, response_pos);
            weighted_stim = stimulus*weight;
            filter_n(:,:,:,filter_pos) = filter_n(:,:,:,filter_pos) + weighted_stim;
        end
    end
    filter_n = filter_n(:,:,channels,:);
    
    filter(i,:,:,:,:) = reshape(filter_n, [1, size(filter_n)]);
end

rf_bg.bg_lum = filter(1,:,:,:,:);
rf_bg.bg_mean = filter(2,:,:,:,:);


if filter_opt.cropped
    rf_bg.filter_opt = rf.filter_opt;
    rf_bg.rf_pos = rf.rf_pos;
    addpath '/nfs/scistore08/joeschgrp/dgupta/codes/retina-analysis/RFAnalysis'
    rf_bg = cropBG(rf_bg);
% else
%     rf_bg.bg_lum = repmat(rf_bg.bg_lum, [n 1 1 1 1]);
%     rf_bg.bg_mean = repmat(rf_bg.bg_mean, [n 1 1 1 1]);
end

rf.bg_lum = rf_bg.bg_lum;
rf.bg_mean = rf_bg.bg_mean;



end

%% Helper functions

function [cropped_filter, rf_pos] = crop_filter(filter_n, rf_size)
% filter_n - filter of one neuron, x*y*channel*latency
% rf_size - required size of cropped filter in pixels. Must be odd, else returned
%            filter will be of size rf_size + 1;
% cropped_filter - crop centered on most active (deviant) pixel of filter,
%            with rf_size/2 padding in x and y.

if mod(rf_size,2) == 0; rf_size = rf_size + 1; end

cropped_filter = zeros(rf_size, rf_size, size(filter_n,3), size(filter_n, 4));

std_map = std(filter_n, 0, [4]);
maximum = max(std_map, [], 'all');
[mix,lini]=find(std_map==maximum);
sizes = size(std_map); [miy, mic] = ind2sub(sizes(2:end), lini);
rf_pos = [mix, miy, mic];
for c = 1:size(filter_n, 3)
    %TODO: maybe pad with mean of each latency
    filter_padded = padarray(filter_n, [floor(rf_size/2), floor(rf_size/2)],mean(filter_n(:,:,c,:),'all'), 'both');
    cropped_filter(:,:,c,:) = filter_padded(mix:mix+rf_size-1,miy:miy+rf_size-1, c, :);
end
end


% Precompute position of response for each stim frame + latency
function response_pos = precompute_respose_pos(stim, filter_opt, cam_times)
response_pos = nan(size(stim.pattern,4), numel(filter_opt.latencies));
% for frame = 1:stim.opt.update_each_nth_frame:numel(stim.opt.Frameinfo.frame_count)
for flipnumber = 1:size(stim.pattern,4)
    frame = (flipnumber-1)*stim.opt.update_each_nth_frame + 1;
    t0 = stim.opt.Frameinfo.frametime(frame);
    if isnan(t0); break; end
    for filter_pos = 1:numel(filter_opt.latencies)
        latency = filter_opt.latencies(filter_pos);
        t = t0 + latency;
        idx = find(cam_times <= t);
        if ~isempty(idx) && (idx(end) >= 1) && (idx(end) <= size(cam_times, 1))
            response_pos(flipnumber, filter_pos) = idx(end);
        end
    end
end
end



% Precompute position of response for each stim frame + latency
function stimulus_pos = precompute_stimulus_pos(stim, filter_opt, cam_times)
stimulus_pos = nan(numel(cam_times), numel(filter_opt.latencies));
% % for frame = 1:stim.opt.update_each_nth_frame:numel(stim.opt.Frameinfo.frame_count)
% for flipnumber = 1:size(stim.pattern,4)
%     frame = (flipnumber-1)*stim.opt.update_each_nth_frame + 1;
%     t0 = stim.opt.Frameinfo.frametime(frame);
%     if isnan(t0); break; end
%     for filter_pos = 1:numel(filter_opt.latencies)
%         latency = filter_opt.latencies(filter_pos);
%         t = t0 + latency;
%         idx = find(cam_times <= t);
%         if ~isempty(idx) && (idx(end) >= 1) && (idx(end) <= size(cam_times, 1))
%             stimulus_pos(flipnumber, filter_pos) = idx(end);
%         end
%     end
% end

frametimes = stim.opt.Frameinfo.frametime;
for response = 1:size(stimulus_pos,1)
    
    t0 = cam_times(response);
    for filter_pos = 1:numel(filter_opt.latencies)
        latency = filter_opt.latencies(filter_pos);
        t = t0 - latency;
        idx = find(frametimes < t);
        if ~isempty(idx) && (idx(end) >= 1) && (idx(end) <= size(frametimes,1))
            frame = idx(end);
           flipnumber = floor(frame/stim.opt.update_each_nth_frame) + 1;
% 
%             %below is for movie_streaming_STA
%             U = stim.opt.update_each_nth_frame;
%             % Match forward mapping frame = (flip-1)*U+1: native frames 1..U -> flip 1, etc.
%             flipnumber = floor((frame - 1) / U) + 1;
%             flipnumber = min(flipnumber, size(stim.pattern, 4));
            
            stimulus_pos(response, filter_pos) = flipnumber;
        end
    end
end
end
