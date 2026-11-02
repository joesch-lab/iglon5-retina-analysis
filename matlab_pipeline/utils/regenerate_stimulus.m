function stim = regenerate_stimulus(options)
opt = options.options;
fields = fieldnames(options);
for i = 1:numel(fields)
    if ~strcmp(fields{i}, 'options')
        opt.(fields{i}) = options.(fields{i});
    end
end

% REMEMBER: update here path of the ptb working location
addpath("<PTB_PATH>");
addpath("<RETINA_PTB_PATH>");

stim = stimulus(opt, "abcd", false);

stim.update_interval = opt.ifi * opt.update_each_nth_frame;
stim.opt = opt;
stim.opt.ArduinoData = [];
stim.opt.Frameinfo.frametime = stim.opt.Frameinfo.frametime - stim.opt.Frameinfo.frametime(1);
if ~strcmp(opt.type, 'checkers'); return; end
stim.height = size(stim.pattern, 1);
stim.width = size(stim.pattern, 2);
stim.channels = size(stim.pattern, 3);
end