function stimulus_duration = stimulus_duration(path, file)
    load([path '\' file], 'options');
    stimulus_duration = (options.stimulus_trial_t*options.trials)*1000;
    if strcmp(options.type,'grating', 'motion_clouds')
        stimulus_duration = stimulus_duration * 8;
    end
end