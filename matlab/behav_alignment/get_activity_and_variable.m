function [fluor, var_vals, cells_per_subset, scans_per_trial, trial_subset_updated] = ...
    get_activity_and_variable(mouse_id, sess_id_or_name, variable, opts, interp_opts)
% Extract 2P activity and corresponding (interpolated) values of 1 or more behavioral variables
% aross subsets of trials and cells of a given mouse and session.
%
% Outputs:
%   fluor: n_neurons x n_scans matrix of fluoresence values
%   var_vals: n_neurons x n_scans matrix of corresponding behavioral values
%       If use_average_scan_time is true, this is a 1 x n_scans vector.
%       If "variable" is non-scalar, this is a cell of the same size containing each matrix.
%       Only scans that all variables provide values for are included in the output.
%   cells_per_subset: array that sums to n_neurons of how to divide matrices into given cell subsets
%   scans_per_trial: array that sums to n_scans of how to divide matrices into trials
%   trial_subset_updated: same as for get_activity_per_trial

arguments
    mouse_id (1,1) string
    sess_id_or_name (1,1) {mustBeA(sess_id_or_name, ["string", "char", "double"])}
    variable variables.Variable
    opts.tag (1,1) string = ""
    opts.rec_type (1,1) string = "learning_ppc"
    opts.uuid string {mustBeScalarOrEmpty} = []
    opts.fluor_var (1,1) string = "F_dff_denoised"
    opts.trial_subset (1,1) trial_subsets.TrialSubset = trial_subsets.All
    opts.cell_subset cell_subsets.CellSubset = cell_subsets.Accepted
        % can be non-scalar to combine multiple subsets; cells per subset is output as 3rd argument
    interp_opts.use_average_scan_time (1,1) logical = false
end

[~, scans_dir] = get_data_dirs(mouse_id, opts.rec_type);

% get fluorescence and behavioral data
vars_pertrial = cell(size(variable));
var_frames_pertrial = cell(size(variable));

optcell = namedargs2cell(opts);
[fluor_pertrial, ~, cells_per_subset, cell_info, trial_subset_updated] = get_activity_per_trial(...
    mouse_id, sess_id_or_name, optcell{:});
for kV = 1:numel(variable)
    [vars_pertrial{kV}, var_frames_pertrial{kV}] = get_variable(mouse_id, sess_id_or_name, variable(kV), ...
        rec_type=opts.rec_type, trial_subset=trial_subset_updated);
end

% map behavioral data onto scans
s_behav = load_vr_data(mouse_id, sess_id_or_name, rec_type=opts.rec_type);
trial_mask = trial_subset_updated.get_mask(s_behav);
imaged_trials_to_use = trial_subset_updated.get_inds_of_imaged(s_behav);
n_trials = sum(trial_mask);

[trial_mappings, trial_mask] = get_vr_times_for_scans_per_trial(...
    mouse_id, sess_id_or_name, opts.rec_type, s_behav, trial_mask);

freeze_frames = get_freeze_frames(s_behav, trial_mask);

var_vals_all = repmat({cell(1, n_trials)}, size(variable));
masked_fluor_all = cell(1, n_trials);

% get numeric session ID
sess_id = parse_session_name(sess_id_or_name);

for kT = 1:n_trials
    n_scans = size(fluor_pertrial{kT}, 2);
    scan_file = fullfile(scans_dir, sprintf('%s_%03d_%03d.mat', ...
        mouse_id, sess_id, imaged_trials_to_use(kT) - 1));  % 0-based

    % we have to get a mask from each variable and then combine them, this is a pain
    % but this allows e.g. including YPosFromCue with a range and then getting some other
    % variables for just those frames around the cue.
    var_scan_masks = true(numel(variable), n_scans);
    interp_vars = cell(size(variable));

    for kV = 1:numel(variable)
        [interp_vars{kV}, var_scan_masks(kV, :)] = interp_quantity_over_roi_times(...
            vars_pertrial{kV}{kT}, cell_info.com_y, cell_info.com_z, ...
            trial_mappings(kT).scan2frame, scan_file, n_scans, ...
            use_average_scan_time=interp_opts.use_average_scan_time, min_frame=1, ...
            max_frame=freeze_frames(kT), quantity_frames=var_frames_pertrial{kV}{kT});
    end

    for kV = 1:numel(variable)
        % subsample each variable by "and" of masks of all other variables
        % at samples that the variable was taken from
        submask = all(var_scan_masks([1:kV-1, kV+1:end], var_scan_masks(kV, :)), 1);
        var_vals_all{kV}{kT} = interp_vars{kV}(:, submask);
    end

    scan_mask = all(var_scan_masks, 1);
    masked_fluor_all{kT} = fluor_pertrial{kT}(:, scan_mask);
end

% concatenate, ensuring the first dimension is correct even if empty
scans_per_trial = cellfun('size', var_vals_all{1}, 2);
n_cells = sum(cells_per_subset);

var_vals = cellfun(@(vv) cell2mat([{zeros(n_cells, 0)}, vv]), var_vals_all, 'uni', false);
if isscalar(variable)
    var_vals = var_vals{1};
end

fluor = cell2mat([{zeros(n_cells, 0)}, masked_fluor_all]);

end
