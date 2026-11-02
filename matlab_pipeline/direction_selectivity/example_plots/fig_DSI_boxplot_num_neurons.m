%% Script for generating boxplot for figure 4.
% change initial path here
path_wt = '<DATA_ROOT>/thy1jrgeco8.5/dsi/grouped_data/all_dsi_Thy1JRGECO8_5.mat';
path_hom = '<DATA_ROOT>/thyjrgeco8.5_iglon5_hom/dsi/grouped_data/all_dsi_IGLON5_hom.mat';


%info about retina
wt_id_retina = [2,3,1,3,3,2,1];
hom_id_retina = [1,1,3,3,3,3,2,1,2,2,3];

%% Load data
data_wt = load(path_wt).data;
data_hom = load(path_hom).data;

%% Display percentage of ON and ON OFF cells per FOV
[n_tot_wt, n_ds_wt, n_on_wt, n_onoff_wt, n_psig_wt]= get_num_cells_ds(data_wt);
[n_tot_hom, n_ds_hom, n_on_hom, n_onoff_hom, n_psig_hom]= get_num_cells_ds(data_hom);

% remove number of noisy cells
noisy_wt = n_ds_wt - ( n_on_wt + n_onoff_wt);
noisy_hom = n_ds_hom - ( n_on_hom + n_onoff_hom);


%% BOXPLOT FOR FIGURE - no het here

boxplot_percentage(n_on_hom, (n_ds_hom-noisy_hom), n_on_wt, (n_ds_wt-noisy_wt), [], [], '% ON cells/ DS cells')
boxplot_percentage(n_onoff_hom, (n_ds_hom - noisy_hom), n_onoff_wt, (n_ds_wt-noisy_wt), [], [], '% ON-OFF cells/ DS cells')
boxplot_percentage((n_ds_hom-noisy_hom), n_tot_hom, (n_ds_wt-noisy_wt), n_tot_wt, [], [], '% DS cells/ tot cells')
boxplot_percentage(n_psig_hom, n_tot_hom, n_psig_wt, n_tot_wt, [], [], '% P-val <0.05 cells/ tot cells')


%% BOXPLOT DIVIDED BY RETINAS (your id vectors are #FOV per retina)

% Expand: retina index for each FOV (length = #recordings/FOVs)
wt_retina_idx  = repelem((1:numel(wt_id_retina))',  wt_id_retina(:));
hom_retina_idx = repelem((1:numel(hom_id_retina))', hom_id_retina(:));

% Sanity checks: these must match your per-FOV vectors (n_tot_*, n_ds_*, etc.)
assert(numel(wt_retina_idx)  == numel(n_tot_wt),  'WT: sum(wt_id_retina) must equal #WT FOVs in data');
assert(numel(hom_retina_idx) == numel(n_tot_hom), 'HOM: sum(hom_id_retina) must equal #HOM FOVs in data');

% Clean DS denominators per FOV (remove noisy DS cells)
ds_clean_wt  = (n_ds_wt  - noisy_wt);
ds_clean_hom = (n_ds_hom - noisy_hom);

% Helper: percent per retina = 100 * sum(num over FOVs in retina) / sum(den over FOVs in retina)
pct_per_retina = @(num, den, rid) ...
    100 .* accumarray(rid, num(:), [], @sum) ./ max(accumarray(rid, den(:), [], @sum), eps);

% --- Compute retina-level percentages ---
pct_on_wt_ret      = pct_per_retina(n_on_wt,     ds_clean_wt,  wt_retina_idx);
pct_on_hom_ret     = pct_per_retina(n_on_hom,    ds_clean_hom, hom_retina_idx);

pct_onoff_wt_ret   = pct_per_retina(n_onoff_wt,  ds_clean_wt,  wt_retina_idx);
pct_onoff_hom_ret  = pct_per_retina(n_onoff_hom, ds_clean_hom, hom_retina_idx);

pct_ds_wt_ret      = pct_per_retina(ds_clean_wt,  n_tot_wt,   wt_retina_idx);
pct_ds_hom_ret     = pct_per_retina(ds_clean_hom, n_tot_hom,  hom_retina_idx);

pct_psig_wt_ret    = pct_per_retina(n_psig_wt,   n_tot_wt,    wt_retina_idx);
pct_psig_hom_ret   = pct_per_retina(n_psig_hom,  n_tot_hom,   hom_retina_idx);

% --- Plot retina-level boxplots using your existing function ---
% Trick: pass denominator=100 so boxplot_percentage plots the percentage values directly.
boxplot_percentage(pct_on_hom_ret,    100*ones(size(pct_on_hom_ret)), ...
                   pct_on_wt_ret,     100*ones(size(pct_on_wt_ret)), ...
                   [], [], '% ON cells / DS cells (per retina)');

boxplot_percentage(pct_onoff_hom_ret, 100*ones(size(pct_onoff_hom_ret)), ...
                   pct_onoff_wt_ret,  100*ones(size(pct_onoff_wt_ret)), ...
                   [], [], '% ON-OFF cells / DS cells (per retina)');

boxplot_percentage(pct_ds_hom_ret,    100*ones(size(pct_ds_hom_ret)), ...
                   pct_ds_wt_ret,     100*ones(size(pct_ds_wt_ret)), ...
                   [], [], '% DS cells / total cells (per retina)');

boxplot_percentage(pct_psig_hom_ret,  100*ones(size(pct_psig_hom_ret)), ...
                   pct_psig_wt_ret,   100*ones(size(pct_psig_wt_ret)), ...
                   [], [], '% P-val <0.05 cells / total cells (per retina)');


%% AUX functions:



function [n_tot, n_ds, n_on, n_onoff, n_psig, n_off] = get_num_cells_ds(data)
    % Function to get total number of cells per recordings in different conditions
    % If any field or array is empty, the function will return 0 for that entry

    n_tot = [];
    n_ds = [];
    n_on = [];
    n_onoff = [];
    n_psig = [];
    n_off = [];

    for ii = 1:size(data, 1)
        % --- DSIs ---
        if isfield(data(ii), 'DSIs') && ~isempty(data(ii).DSIs)
            n_tot = [n_tot; size(data(ii).DSIs, 1)];
        else
            n_tot = [n_tot; 0];
        end

        % --- idx_above_thr ---
        if isfield(data(ii), 'idx_above_thr') && ~isempty(data(ii).idx_above_thr)
            n_ds = [n_ds; size(data(ii).idx_above_thr, 1)];
        else
            n_ds = [n_ds; 0];
        end

        % --- aligned_ds.on_idxs ---
        if isfield(data(ii), 'aligned_ds') && isfield(data(ii).aligned_ds, 'on_idxs') && ...
                ~isempty(data(ii).aligned_ds.on_idxs)
            n_on = [n_on; size(data(ii).aligned_ds.on_idxs, 2)];
        else
            n_on = [n_on; 0];
        end

        % --- aligned_ds.off_idxs ---
        if isfield(data(ii), 'aligned_ds') && isfield(data(ii).aligned_ds, 'off_idxs') && ...
                ~isempty(data(ii).aligned_ds.off_idxs)
            n_off = [n_off; size(data(ii).aligned_ds.off_idxs, 2)];
        else
            n_off = [n_off; 0];
        end

        % --- aligned_ds.on_off_idxs ---
        if isfield(data(ii), 'aligned_ds') && isfield(data(ii).aligned_ds, 'on_off_idxs') && ...
                ~isempty(data(ii).aligned_ds.on_off_idxs)
            n_onoff = [n_onoff; size(data(ii).aligned_ds.on_off_idxs, 2)];
        else
            n_onoff = [n_onoff; 0];
        end

        % --- DSp significance ---
        if isfield(data(ii), 'DSp') && ~isempty(data(ii).DSp)
            sigpi = find(data(ii).DSp < 0.05);
            n_psig = [n_psig; numel(sigpi)];
        else
            n_psig = [n_psig; 0];
        end
    end
end



