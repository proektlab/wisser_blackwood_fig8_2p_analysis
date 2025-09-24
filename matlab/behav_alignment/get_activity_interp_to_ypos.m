function [fluor, y_axis, cells_per_subset, trial_subset_updated, y_axis_frames] = ...
    get_activity_interp_to_ypos(mouse_id, sess_id_or_name, load_opts, interp_opts)
% Extract 2P activity and interpolate (time warp) to align with y position
% Discards backtrack periods and then interpolates.
% If cue_aligned is true, 0 = cue location, else 0 = start location.
% Defaults for ypos min/max/step are only appropriate for cue_aligned=false.
%
% Outputs:
%   fluor: n_neurons x ypos x trials matrix of fluoresence values
%       This may include nans for trials where the mouse did not reach every
%       location in ypos (particularly when cue_aligned=true).
%   y_axis: ypos x 1 vector of position values (determined by ypos_{min,max,step})
%   cells_per_subset: like for get_activity_and_variable, how to break up the rows of fluor
%       to obtain groups of cells if cell_subset is nonscalar
%   trial_subset_updated: same as for get_activity_per_trial
%   y_axis_frames: ypos x trials matrix of fractional frames used per trial

arguments
    mouse_id (1,1) string
    sess_id_or_name {mustBeA(sess_id_or_name, ["string", "char", "double"])}
    load_opts.tag (1,1) string = ""
    load_opts.rec_type (1,1) string = "learning_ppc"
    load_opts.fluor_var (1,1) string = "F_dff_denoised"
    load_opts.uuid string {mustBeScalarOrEmpty} = []
    load_opts.trial_subset (1,1) trial_subsets.TrialSubset = trial_subsets.All
    load_opts.cell_subset cell_subsets.CellSubset = cell_subsets.Accepted
    interp_opts.cue_aligned (1,1) logical = false
    interp_opts.ypos_min (1,1) double = 0
    interp_opts.ypos_max (1,1) double = units2cm(385)  % cm relative to start
    interp_opts.ypos_step (1,1) double = 0.1  % in cm
end

% get activity with Y position
if interp_opts.cue_aligned
    ypos_var = variables.YPosFromCue;
else
    ypos_var = variables.YPosFromStart;
end

% changed 8/24/25: get ypos without interpolating (should be more accurate)
% (in practice it looks about the same)
optcell = namedargs2cell(load_opts);
[fluor_pertrial, fluor_frames, cells_per_subset, ~, trial_subset_updated] = ...
    get_activity_per_trial(mouse_id, sess_id_or_name, optcell{:});
n_units = sum(cells_per_subset);

[ypos_pertrial, ypos_frames] = get_variable(mouse_id, sess_id_or_name, ypos_var, ...
    rec_type=load_opts.rec_type, trial_subset=trial_subset_updated);

n_trials = length(fluor_pertrial);

% process each trial
y_axis = interp_opts.ypos_min:interp_opts.ypos_step:interp_opts.ypos_max;
fluor = zeros(n_units, length(y_axis), n_trials);
y_axis_frames = zeros(length(y_axis), n_trials);

for kT = 1:n_trials
    this_ypos = ypos_pertrial{kT}(:)';
    n_samps = length(this_ypos);

    % discard any backtrack periods
    % find farthest point reached at each time
    max_reached = arrayfun(@(k) max(this_ypos(1:k)), 1:n_samps);
    backtrack_amount = max_reached - this_ypos;
    % diff must be strictly positive for unique interp points
    pos_diff = [true, diff(this_ypos) > 0];
    b_keep = backtrack_amount == 0 & pos_diff;
    keep_frames = ypos_frames{kT}(b_keep);
    ypos_vals = this_ypos(b_keep);
    y_axis_frames(:, kT) = interp1(ypos_vals, keep_frames, y_axis);

    for kU = 1:n_units
        % interpolate fluor separately for each unit
        fluor(kU, :, kT) = interp1(fluor_frames{kT}(kU, :), fluor_pertrial{kT}(kU, :), y_axis_frames(:, kT));
    end
end

end
