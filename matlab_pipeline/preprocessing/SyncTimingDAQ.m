function timing = SyncTimingDAQ(path)

%%
% Performs the preprocessing for the recordings of one field of view,
% which can include multiple stimuli, but should have one continuous camera
% recording.
% Assumes that all the camera frames are in a 'camera' subfolder and the
% DAQ & PTB data are in stimulus-specific files in the 'stimuli'
% subdirectory
%
% We are trying to synchronise 3 different clocks here:
% 1. Camera, 2. DAQ, 3. PTB/PC
%  - Camera is triggered by DAQ, and its readout signal is recorded back by
%       the daq
%  - Time of first red frame (on DAQ clock) is found from photodiode recording
%  - Time of first red frame (on PC clock) is read from PTB data
% Thus we can get the difference of all three clocks wrt DAQ clock,
% which will be our main timestamp
%

% clear;
% path = '<RAW_DATA_ROOT>\20200506_UV\20200506-164150';

%%
fprintf('Getting timing of each stimulus..\n');
stimulii_tdms = dir(fullfile(path, 'stimulii', '*_stim_*.tdms'));
stimulii_mat = dir(fullfile(path, 'stimulii', 'stim_*.mat'));
for stimulus = stimulii_tdms'
    
    %Get the corresponding .mat file of this stim
    splitted = split(stimulus.name, '_');
    splitted = split(splitted{3}, '.');
    num = str2double(splitted{1});
    stimulus_mat = stimulii_mat(num);
    load(fullfile(stimulus_mat.folder, stimulus_mat.name), 'options', 'tsecbegin', 'tsecend', 'timestart', 'timeend')
    timing(num).type = options.type;
    timing(num).ptb.tsecbegin = tsecbegin;
    timing(num).ptb.timestart = timestart;
    timing(num).ptb.tsecend = tsecend;
    timing(num).ptb.timeend = timeend;
    timing(num).duration = stimulus_duration(stimulus_mat.folder, stimulus_mat.name);

    fprintf('Getting data for: stim %d %s\n', num, options.type);
    
    % Get timing info from DAQ signals
    daq_data = read_tdms(stimulus.folder, stimulus.name);
    timing(num).daq = daq_data;
end

% Bugfix: between some pairs of tdms files, there is a delay in the time
% reported by the second tdms file. Temporarily find and correct for such lags.
% Potential reason: race condition in Labview code when it tries to start a
% new file for each stimulus. Sometimes a new file is created, sometime a new sample (1s of
% data) is read
lagfix = seconds(0);
for num = 2:numel(timing)
    this_stim_start = timing(num).daq.start_time;
    prev_stim_end = timing(num-1).daq.start_time + seconds((size(timing(num-1).daq.pd_data,1)-1)*timing(num).daq.sampling_resolution);
    lag = this_stim_start - prev_stim_end;
    if lag > 2*seconds(timing(num).daq.sampling_resolution)
        fprintf("Found lag of %d seconds\n", seconds(lag));
        lagfix = lag - seconds(timing(num).daq.sampling_resolution);
        for i = num:numel(timing)
            timing(i).daq.start_time = timing(i).daq.start_time - lagfix;
        end
    end
end
for num = 1:numel(timing)
     timing(num).daq.sampling_timestamps = timing(num).daq.start_time + seconds((0:size(timing(num).daq.pd_data,1)-1)*timing(num).daq.sampling_resolution);
end

% Find start and end frame for each stim (on DAQ clock)
for num = 1:numel(timing)
    % red_frame_daq: time of first red frame (stim onset)
    % last_red_frame_daq: time of last red frame (stim offset if red is
    % present throughout the stimulus)
    [red_frame_daq, last_red_frame_daq] = detect_events_daq(timing(num).daq, num, timing(num).type);
    timing(num).red_frame_daq = red_frame_daq;
    timing(num).last_red_frame_daq = last_red_frame_daq;
end


% Get number of actual camera frames from suite2p output
% found = false;
% ca_filepath = fullfile(path, 'chunked', 'suite2p', 'plane0', 'Fall.mat');
% if exist(ca_filepath, 'file'); found = true; end
% if ~found
%     ca_filepath = fullfile(path, 'suite2p', 'plane0', 'Fall.mat'); % Try alternate location
%     if exist(ca_filepath, 'file'); found = true; end
% end
% if ~found
%     ca_filepath = fullfile(path, 'camera', 'suite2p', 'plane0', 'Fall.mat'); % Try alternate location
%     if exist(ca_filepath, 'file'); found = true; end
% end
% if ~found
%     fprintf("Error! Could not find traces in path: %s\n", path);
%     return;
% end
% 
% ca_traces = matfile(ca_filepath);
% F = ca_traces.F; 
% actual_frames = size(F, 2);
% clear ca_traces;



images = dir(fullfile(path, 'camera', 'image*.tiff'));
actual_frames = numel(images);

% Get timestamps of individual frames
cam_timestamps = camera_daq_times(timing);
found_frames = numel(cam_timestamps);

%Bugfix if start of camera signal was missed by daq
delta = actual_frames - found_frames;
if delta < 50
    sep = mean(diff(cam_timestamps));
    fake_timestamps = (cam_timestamps(1)-delta*sep):sep:(cam_timestamps(1)-sep);
    cam_timestamps = [fake_timestamps'; cam_timestamps];
end
assert(numel(cam_timestamps) == actual_frames);

    
    
    
for num = 1:numel(timing)
    % Find start frame (first camera frame after red frame on DAQ)
    idx = find(cam_timestamps > timing(num).red_frame_daq);
    timing(num).start_frame = idx(1);
    clear idx;

    % Base stimulus end time:
    %  - For 'movie_streaming', use last red frame from photodiode (red
    %    present throughout the stimulus).
    %  - For all other stimuli, use PTB duration from stimulus options.
    if strcmp(timing(num).type, 'movie_streaming')
        stim_end_time = timing(num).last_red_frame_daq;
    else
        stim_end_time = timing(num).red_frame_daq + seconds(timing(num).duration);
    end

    % Clamp to next stimulus onset - avoids overlap and handles stims that
    % are effectively shorter than their nominal duration
    if num < numel(timing)
        stim_end_time = min(stim_end_time, timing(num+1).red_frame_daq);
    end

    % Clamp to last available camera frame - needed for stimuli that run
    % longer than the camera recording
    stim_end_time = min(stim_end_time, cam_timestamps(end));

    % Convert end time to frame index, with safe fallback if we hit the end
    idx = find(cam_timestamps > stim_end_time);
    if ~isempty(idx)
        timing(num).end_frame = idx(1) - 1;
    else
        timing(num).end_frame = numel(cam_timestamps);
    end
    clear idx;

    timing(num).cam_timestamps = cam_timestamps(timing(num).start_frame:timing(num).end_frame);
    
    % Find start and end frame for each daq file (for debugging timing issues)
%     idx = find(cam_timestamps >= timing(num).daq.start_time);
%     timing(num).daq.start_frame = idx(1);
%     clear idx;
%     idx = find(cam_timestamps <= timing(num).daq.start_time + seconds(timing(num).daq.sampling_resolution*size(timing(num).daq.cam_data,1)));
%     timing(num).daq.end_frame = idx(end);
%     clear idx;   
    

end
fprintf('..done\n');


%% SAVE timings to a .mat file

fprintf("Saving timings\n");
timing_filename = fullfile(path,'timing_data.mat');
outputfile=matfile(timing_filename,'writable',true); %create output file
outputfile.timing = timing;
outputfile.cam_timestamps = cam_timestamps;
outputfile.actual_frames = actual_frames;
outputfile.found_frames = found_frames;


end


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Helper functions
%
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function millisec_time = camera_metadata_times(path) 
%Metadat is saved in .tiff only by the PVCAM.exe software, not by PVCAM
%labview VI
files = dir([path '\camera']);
microsec_time = zeros(numel(files(3:end)), 1);
for file = files(3:end)'
    filename = [file.folder '\' file.name];
    all_metadata = imfinfo(filename);
    all_metadata = all_metadata.ImageDescription;
    splitted = split(all_metadata);
    boftime = splitted{6};
    boftime = split(boftime, '=');
    boftime = boftime{2};
    boftime = str2num(boftime(1:end-2));
    frame_nr = splitted{3};
    frame_nr = split(frame_nr, '=');
    frame_nr = str2num(frame_nr{2});
    microsec_time(frame_nr, 1) = boftime;
end
%     save([path '\camera_timestamps_microseconds.mat'], 'microsec_time');
millisec_time = (microsec_time - microsec_time(1))/ 1000;
end

function cam_timestamps = camera_expected_times(path, camera_start_time, exposure_time)
files = dir(fullfile(path, 'camera', '*.tiff'));
exp_duration = numel(files)*exposure_time;
secs = 0:exposure_time:exp_duration;
cam_timestamps = camera_start_time + seconds(secs);
end

function cam_timestamps = camera_daq_times(timing)
%Use the readout signal of the camera to get back timestamps of each frame
cam_all = timing(1).daq.cam_data;
pd_all = timing(1).daq.pd_data;
for i = 2:numel(timing)
    cam_all = [cam_all; timing(i).daq.cam_data];
    pd_all = [pd_all; timing(i).daq.pd_data];
end

%Bugfix, camera seems to be generating some trigger-outs even before any
%frames start getting captured. So only look for camera frames ~10s before
%first stim onset
start_t = timing(1).red_frame_daq - seconds(10);
ignore_idx = timing(1).daq.sampling_timestamps < start_t;
cam_all(ignore_idx) = 0;
d = diff(cam_all);
idx = find(d > 2);

dif_idx = diff(idx);
idx(dif_idx < 2) = [];
cam_timestamps = timing(1).daq.start_time + seconds(timing(1).daq.sampling_resolution*idx);
end

function output = stimulus_duration(path, file)
%Duration of a stimulus, including the intertrial interval but excluding
%the init and exit acclimatizing period
load([path '\' file], 'options');
output = options.stimulus_trial_t;
if isfield(options, 'wait_intertrial')
    output = output + options.wait_intertrial;
end
output = output*options.trials;
if isfield(options, 'subtrials')
    output = output*options.subtrials;
end
% patch to solve the issue of wait intertrial (duration is longer than cam
% timestamp)
if isfield(options, 'subtrials') &&  isfield(options, 'wait_intertrial')
    output = output - options.wait_intertrial; %remove the initial wait (before the red frame)
end
end


%Find the time when the first stim frame was detected and when camera
%started saving. Also returns the time of the last red frame (useful when
%red is present throughout the entire stimulus, e.g. movie_streaming).
function [red_time_daq_first, red_time_daq_last] = detect_events_daq(daq_data, num, type)

persistent pd_thresh;

start_t = daq_data.start_time;

if isempty(pd_thresh)
    pd_thresh = 0.6;
end

daq_data.pd_data(daq_data.pd_data > 2*pd_thresh) = 0;
daq_data.pd_data(1:2000) = 0; %ignore first 2 seconds

idx = find(daq_data.pd_data > pd_thresh);
dif_idx = diff(idx(1:50));

del_idx = find(dif_idx>200);
if  del_idx
    idx(1:del_idx(1))=[];
end

idx(dif_idx>7) = [];    %differences between consecutive trains of peaks indicating red frame should be under 7ms
if dif_idx(1) > 100 %if longer than 10ms, probably artifact
    idx(1) = [];
end

figure;
plot(daq_data.pd_data);
hold on
thresh_line = line([0 length(daq_data.pd_data)],[pd_thresh pd_thresh],'Color','red','LineStyle','--');

while numel(idx) == 0
    new_thresh = input("Did not find start of red frames, enter new threshold:");
    pd_thresh = new_thresh;
    delete(thresh_line);
    idx = find(daq_data.pd_data > pd_thresh);
    thresh_line = line([0 length(daq_data.pd_data)],[pd_thresh pd_thresh],'Color','red','LineStyle','--');
end

stem(idx(1),daq_data.pd_data(idx(1)))
title(['stim ',num2str(num),' ',type]);
% pd_thresh = input("Choose pd threshold based on data");
% First red frame (stim onset)
red_time_daq_first = start_t + seconds(0.001*idx(1));
% Last red frame (stim offset when red is present throughout)
red_time_daq_last = start_t + seconds(0.001*idx(end));
end


function daq_data = read_tdms(path, file)
% Adapted from NI website: http://www.ni.com/example/30957/en/
daq_data.sampling_resolution = 0.001;


DDC_FILE_NAME					=	'name';
DDC_FILE_DESCRIPTION			=	'description';
DDC_FILE_TITLE					=	'title';
DDC_FILE_AUTHOR					=	'author';
DDC_FILE_DATETIME				=	'datetime';
DDC_CHANNELGROUP_NAME			=	'name';
DDC_CHANNELGROUP_DESCRIPTION	=	'description';
DDC_CHANNEL_NAME				=	'name';
pwd = mfilename('fullpath'); %Assumes retina-analysis\matlab_tdms\ folder location
[pwd, ~,~] = fileparts(pwd);
NI_TDM_DLL_Path                 = fullfile(pwd, 'matlab_tdms\dev\bin\64-bit\nilibddc.dll');
NI_TDM_H_Path                   = fullfile(pwd, 'matlab_tdms\dev\include\64-bit\nilibddc_m.h');
[~,dllfile,~] = fileparts(NI_TDM_DLL_Path);
libname=strtok(dllfile,'.');
Data_Path = fullfile(path, file);

%Load nilibddc.dll (Always call 'unloadlibrary(libname)' after finished using the library)
loadlibrary(NI_TDM_DLL_Path,NI_TDM_H_Path);

%Open the file (Always call 'DDC_CloseFile' when you are finished using a file)
fileIn = 0;
[err,dummyVar,dummyVar,file]=calllib(libname,'DDC_OpenFileEx',Data_Path,'',1,fileIn);


%Get channel groups (DAQmx can save as groups of channels, we use only one group)
%Get the number of channel groups
numgrpsIn = 0;
[err,numgrps]=calllib(libname,'DDC_GetNumChannelGroups',file,numgrpsIn);
%Get channel groups only if the number of channel groups is greater than zero
if numgrps>0
    %Initialize an array to hold the desired number of groups
    pgrps=libpointer('int64Ptr',zeros(1,numgrps));
    [err,grps]=calllib(libname,'DDC_GetChannelGroups',file,pgrps,numgrps);
end
for i=1:numgrps %For each channel group
    %Get channel group name property
    grpnamelenIn = 0;
    [err,dummyVar,grpnamelen]=calllib(libname,'DDC_GetChannelGroupStringPropertyLength',grps(i),DDC_CHANNELGROUP_NAME,grpnamelenIn);
    if err==0 %Only proceed if the property is found
        %Initialize a string to the length of the property value
        pgrpname=libpointer('stringPtr',blanks(grpnamelen));
        [err,dummyVar,grpname]=calllib(libname,'DDC_GetChannelGroupProperty',grps(i),DDC_CHANNELGROUP_NAME,pgrpname,grpnamelen+1);
        setdatatype(grpname,'int8Ptr',1,grpnamelen);
    else
        grpname=libpointer('stringPtr','');
    end
    
    %Get channel group description property
    grpdesclenIn = 0;
    [err,dummyVar,grpdesclen]=calllib(libname,'DDC_GetChannelGroupStringPropertyLength',grps(i),DDC_CHANNELGROUP_DESCRIPTION,grpdesclenIn);
    if err==0 %Only proceed if the property is found
        %Initialize a string to the length of the property value
        pgrpdesc=libpointer('stringPtr',blanks(grpdesclen));
        [err,dummyVar,grpdesc]=calllib(libname,'DDC_GetChannelGroupProperty',grps(i),DDC_CHANNELGROUP_DESCRIPTION,pgrpdesc,grpdesclen+1);
    end
%     
%     figure('Name',char(grpname.Value));
%     hold on;
    
    %Get channels
    numchansIn = 0;
    %Get the number of channels in this channel group
    [err,numchans]=calllib(libname,'DDC_GetNumChannels',grps(i),numchansIn);
    %Get channels only if the number of channels is greater than zero
    if numchans>0
        %Initialize an array to hold the desired number of channels
        pchans=libpointer('int64Ptr',zeros(1,numchans));
        [err,chans]=calllib(libname,'DDC_GetChannels',grps(i),pchans,numchans);
    end
    channames=cell(1,numchans);
    for j=1:numchans %For each channel in the channel group
        %Get channel name property
        channamelenIn = 0;
        [err,dummyVar,channamelen]=calllib(libname,'DDC_GetChannelStringPropertyLength',chans(j),DDC_CHANNEL_NAME,channamelenIn);
        if err==0 %Only proceed if the property is found
            %Initialize a string to the length of the property value
            pchanname=libpointer('stringPtr',blanks(channamelen));
            [err,dummyVar,channame]=calllib(libname,'DDC_GetChannelProperty',chans(j),DDC_CHANNEL_NAME,pchanname,channamelen+1);
            setdatatype(channame,'int8Ptr',1,channamelen);
            channames{j}=char(channame.Value);
        else
            channames{j}='';
        end
        
        %Get timestamp of first sample
        yearIn = 0;
        monthIn = 0;
        dayIn = 0;
        hourIn = 0;
        minuteIn = 0;
        secondIn = 0;
        msecondIn = 0;
        wkdayIn = 0;
        [err,dummyVar,year,month,day,hour,minute,second,msecond,wkday]=calllib(libname,'DDC_GetChannelPropertyTimestampComponents',chans(j),'wf_start_time',yearIn,monthIn,dayIn,hourIn,minuteIn,secondIn,msecondIn,wkdayIn);
        daq_data.start_time = datetime(year, month, day, hour, minute, second, msecond);
%         daq_data.start_time.msecond = msecond;
        
        %Get channel data type
        typeIn = 0;
        [err,type]=calllib(libname,'DDC_GetDataType',chans(j),typeIn);
        
        %Get channel values if data type of channel is double (DDC_Double = 10)
        if strcmp(type,'DDC_Double')
            numvalsIn = 0;
            [err,numvals]=calllib(libname,'DDC_GetNumDataValues',chans(j),numvalsIn);
            %Initialize an array to hold the desired number of values
            pvals=libpointer('doublePtr',zeros(1,numvals));
            [err,vals]=calllib(libname,'DDC_GetDataValues',chans(j),0,numvals,pvals);
            setdatatype(vals,'doublePtr',1,numvals);
            
            %Add channel values to a matrix. The comment, #ok<AGROW>, at
            %the end of the line prevents warnings about the matrix needing
            %to allocate more memory for the added values.
            chanvals(:,j)=(vals.Value); %#ok<AGROW>
        end
    end
end

daq_data.pd_data = chanvals(:,1);
daq_data.cam_data = chanvals(:,2);

clear chanvals;

%Close file
err = calllib(libname,'DDC_CloseFile',file);

%Unload nilibddc.dll
unloadlibrary(libname);

end

