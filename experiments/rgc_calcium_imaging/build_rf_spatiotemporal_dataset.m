% build_rf_spatiotemporal_dataset.m
%
% Spatiotemporal receptive field of the DSGCs (Extended Data Figure 13b). Writes
%   data/RGCs_calcium_imaging/rgc_spatiotemporal_rf.mat
%
% For every DSGC with RF SNR > 15 dB (cells.has_maps of rgc_receptive_fields.mat, built by build_rf_dataset.m)
% the normalised RF of every latency is aligned to the PD and averaged over rows 20:80, the part of the RF around
% the centre, as in get_temporalspatial_RF_together.m (retina_analysis_Matlab/receptive_fields):
%   normalize_filter.m (retina-analysis/RFAnalysis), align_and_average_matrices.m (receptive_fields).
% Inputs (not in the repository): the per-recording rfs_of_*.mat of build_rf_dataset.m (v7.3, 1-3 GB each) and
% the per-recording latency shifts delta_shift_{wt,hom}.mat (frames; recording k = k-th rfs_of_*.mat sorted by name).
% The cells are matched to the ROIs of the recordings by their order and checked against rgc_receptive_fields.mat
% (number of ROIs, SNR, and the shape of the aligned RF at the peak-variance latency; the stored RF is the average of
% 9 latencies around the peak, from RFMapping's split_spatiotemporal.m, so the two are similar but not equal).
%
% Run from MATLAB:  run('experiments/rgc_calcium_imaging/build_rf_spatiotemporal_dataset.m')
%   Override paths with IGLON5_DATA_RETINA, IGLON5_RF_ANALYSIS (retina-analysis/RFAnalysis), IGLON5_RF_CODE.

clear;
D = env_or('IGLON5_DATA_RETINA', '/path/to/data_retina');
addpath(env_or('IGLON5_RF_ANALYSIS', fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'matlab_pipeline', 'RFAnalysis')));
addpath(env_or('IGLON5_RF_CODE', fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'matlab_pipeline', 'RFAnalysis')));
in.WT = struct('dir', fullfile(D, 'thy1jrgeco8.5/rf'), 'delta', 'delta_shift_wt.mat', 'var', 'delta_wt_map');
in.KO = struct('dir', fullfile(D, 'thyjrgeco8.5_iglon5_hom/rf'), 'delta', 'delta_shift_hom.mat', 'var', 'delta_hom_map');
PX_UM = 10;

repo_dir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_dir = fullfile(repo_dir, 'data', 'RGCs_calcium_imaging');
R = load(fullfile(out_dir, 'rgc_receptive_fields.mat'));

cells = struct('dataset_row', [], 'genotype', {{}}, 'rf_fov', [], 'recording_id', {{}}, 'roi', [], 'pd_theta', [], ...
    't_peak', []);
recordings = struct('genotype', {{}}, 'rf_fov', [], 'recording_id', {{}}, 'shift_frames', [], 'n_cells', [], ...
    'check_max_abs_diff', []);
spatio_temp = [];                                   % cell x latency x x
latencies = [];

for g = {'WT', 'KO'}
    G = g{1};
    names = sort({dir(fullfile(in.(G).dir, 'rfs_of_*.mat')).name});
    shifts = load(fullfile(in.(G).dir, in.(G).delta)).(in.(G).var);
    assert(numel(shifts) == numel(names), '%s: %d shifts, %d recordings', G, numel(shifts), numel(names));
    for k = 1:numel(names)
        rows = find(strcmp(R.cells.genotype, G) & R.cells.rf_fov == k);       % all ROIs of the recording, in order
        roi = find(R.cells.has_maps(rows) == 1);                              % DSGCs with SNR > 15 dB
        sel = rows(roi);
        rec = regexp(names{k}, '\d{8}-\d{6}', 'match', 'once');
        fprintf('%s %d/%d  %s: %d ROIs, %d DSGCs\n', G, k, numel(names), rec, numel(rows), numel(roi));
        recordings.genotype{end + 1, 1} = G;
        recordings.rf_fov(end + 1, 1) = k;
        recordings.recording_id{end + 1, 1} = rec;
        recordings.shift_frames(end + 1, 1) = shifts(k);
        recordings.n_cells(end + 1, 1) = numel(sel);
        if isempty(sel), recordings.check_max_abs_diff(end + 1, 1) = NaN; continue; end

        rf = load(fullfile(in.(G).dir, names{k})).rf;
        assert(size(rf.filter, 1) == numel(rows), 'ROI count differs from the dataset');
        snr = arrayfun(@(i) first_or_zero(rf.gaussianProps(i).peak2noise_log), roi);
        assert(max(abs(snr(:) - R.cells.snr_db(sel))) < 1e-6, 'SNR differs from the dataset: ROI order?');
        if isempty(latencies), latencies = rf.filter_opt.latencies(:)'; end

        n = numel(roi);
        nf = normalize_filter(rf.filter(roi, :, :, :, :));                    % squeeze: cell x x x y x latency
        nf = reshape(nf, n, size(rf.filter, 2), size(rf.filter, 3), size(rf.filter, 5));   % also for a single cell
        [u, v] = pol2cart(R.cells.theta(sel), ones(n, 1));
        invert = zeros(n, 1);
        t_peak = zeros(n, 1);
        for c = 1:n
            t_peak(c) = rf.splitrf{1, roi(c)}.t;                              % latency of the peak variance
            invert(c) = mean(nf(c, 48:52, 48:52, t_peak(c)), 'all') > 0;      % flag an ON centre
        end
        nT = size(nf, 4);
        S = zeros(nT, size(nf, 2), n, 'single');                              % latency x x x cell
        for i = 1:nT
            M = permute(reshape(nf(:, :, :, i), n, size(nf, 2), size(nf, 3)), [2 3 1]);
            A = align_and_average_matrices(u, v, double(M), 0, invert);
            S(i, :, :) = reshape(mean(A(20:80, :, :), 1), size(nf, 2), n);
        end

        % check: the aligned RF at the peak-variance latency is similar to the stored PD-aligned spatial RF (9-latency average)
        d = zeros(n, 1);
        for c = 1:n
            stored = squeeze(mean(R.maps.rf_spatial_pd(sel(c), 20:80, :), 2));
            d(c) = max(abs(S(t_peak(c), :, c)' - stored));
        end
        recordings.check_max_abs_diff(end + 1, 1) = max(d);
        fprintf('    max |S(t_peak) - stored RF| = %.3g\n', max(d));

        for c = 1:n
            cells.dataset_row(end + 1, 1) = sel(c);
            cells.genotype{end + 1, 1} = G;
            cells.rf_fov(end + 1, 1) = k;
            cells.recording_id{end + 1, 1} = rec;
            cells.roi(end + 1, 1) = roi(c);
            cells.pd_theta(end + 1, 1) = R.cells.theta(sel(c));
            cells.t_peak(end + 1, 1) = t_peak(c);
        end
        spatio_temp = cat(1, spatio_temp, permute(S, [3 1 2]));
        clear rf nf S M A
    end
end

info = struct();
info.description = ['Spatiotemporal RF of the DSGCs with RF SNR > 15 dB (Thy1-jRGECO1a, Iglon5 WT and KO), ' ...
    'for Extended Data Figure 13b.'];
info.spatio_temp = ['[cell x latency x x]: normalised RF (normalize_filter.m) of every latency, rotated so the PD ' ...
    'points to +x (align_and_average_matrices.m, centre sign as in the original script) and averaged over rows 20:80. ' ...
    'No latency shift applied.'];
info.cells = ['dataset_row (row of rgc_receptive_fields.mat), genotype, rf_fov, recording_id, roi (index in the ' ...
    'recording), pd_theta (rad), t_peak (latency index of the peak variance)'];
info.recordings = ['shift_frames: latency shift of the recording (delta_shift_*.mat; frames of the latency axis); ' ...
    'check_max_abs_diff: max |aligned RF at t_peak - rf_spatial_pd| over the recording''s cells'];
info.latencies_s = 'latency of each frame (s); x positions are (0:100) * px_size_um';
px_size_um = PX_UM;
latencies_s = latencies;
save(fullfile(out_dir, 'rgc_spatiotemporal_rf.mat'), 'info', 'cells', 'recordings', 'spatio_temp', ...
    'latencies_s', 'px_size_um', '-v7');
dd = dir(fullfile(out_dir, 'rgc_spatiotemporal_rf.mat'));
fprintf('Saved rgc_spatiotemporal_rf.mat (%.1f MB), %d cells\n', dd.bytes / 1e6, size(spatio_temp, 1));

function v = first_or_zero(x)
    if isempty(x), v = 0; else, v = x(1); end
end

function v = env_or(name, default)
    v = getenv(name);
    if isempty(v), v = default; end
end
