function [var_vals, var_frames] = get_variable(mouse_id, sess_id_or_name, variable, opts)
% Extract values of one or more of the behavioral correlates defined under +variables across
% subsets of trials and cells for a given mouse and session.
% By default does not exclude trials that were not imaged, but if comparing with imaging data, 
% remember to include trial_subsets.Imaged as the trial_subset or a superset of the trial_subset.
%
% Outputs:
%   var_vals: n_vars x n_trials cell of vectors of behavioral values across VR frames
%   var_frames: n_vars x n_trials cell of vectors of VR frame indices

arguments
    mouse_id (1,1) string
    sess_id_or_name {mustBeA(sess_id_or_name, ["string", "char", "double"])}
    variable variables.Variable
    opts.rec_type (1,1) string = "learning_ppc"
    opts.trial_subset (1,1) trial_subsets.TrialSubset = trial_subsets.All
end

% get trials to use
s_behav = load_vr_data(mouse_id, sess_id_or_name, rec_type=opts.rec_type);
trial_mask = opts.trial_subset.get_mask(s_behav);
trials_to_use = find(trial_mask);
trial_mappings = get_vr_times_for_scans_per_trial(...
    mouse_id, sess_id_or_name, opts.rec_type, s_behav, trial_mask);

var_vals = cell(numel(variable), length(trials_to_use));
var_frames = cell(numel(variable), length(trials_to_use));

for kV = 1:length(variable)
    [var_vals(kV, :), var_frames(kV, :)] = arrayfun(@(trial_num, mapping)...
        variable(kV).get_vals(s_behav, trial_num, mapping), ...
        trials_to_use(:)', trial_mappings(:)', 'uni', false);
end

end