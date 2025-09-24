function [fluor, frames, cells_per_subset, cell_info, trial_subset_updated] = ...
    get_activity_per_trial(mouse_id, sess_id_or_name, opts)
% Extract 2P activity along with the corresponding VR frames of a given mouse and session
% across given subsets of trials and cells.
%
% Outputs:
%   fluor: 1 x n_trials cell of
%       n_neurons x n_scans matrices of fluoresence values (reading from the fluor_var field)
%   frames: 1 x n_trials cell of
%       n_neurons x n_scans matrices of interpolated VR frame numbers (per-trial, interpolated based on COM)
%   cells_per_subset: array that sums to n_neurons of how to divide matrices into given cell subsets
%   cell_info: n_neurons-height table of info about each included cell
%   trial_subset_updated: TrialSubset that takes opts.trial_subset into account as well as which
%       trials are imaged/included in the given analysis.

arguments (Input)
    mouse_id (1,1) string
    sess_id_or_name {mustBeA(sess_id_or_name, ["string", "char", "double"])}
    opts.tag (1,1) string = ""
    opts.rec_type (1,1) string = "learning_ppc"
    opts.fluor_var (1,1) string = "F_dff_denoised"
    opts.trial_subset (1,1) trial_subsets.TrialSubset = trial_subsets.All
    opts.cell_subset cell_subsets.CellSubset = cell_subsets.Accepted
        % can be non-scalar to combine multiple subsets; cells per subset is output as 3rd argument
    opts.uuid string {mustBeScalarOrEmpty} = []
end

arguments (Output)
    fluor (1,:) cell
    frames (1,:) cell
    cells_per_subset (:,1) double {mustBeInteger}
    cell_info table
    trial_subset_updated (1,1) trial_subsets.IncludedIn
end

if isempty(opts.uuid)
    opts.uuid = get_latest_exported_cnmf_uuid(mouse_id, sess_id_or_name, tag=opts.tag, ...
        rec_type=opts.rec_type);
end

% find which trials we need
% trial mask gets updated to only use included imaged trials
trial_subset_updated = trial_subsets.IncludedIn(mouse_id, sess_id_or_name, tag=opts.tag, ...
    rec_type=opts.rec_type, uuid=opts.uuid);
trial_subset_updated.Supersets(1, end+1) = opts.trial_subset;

% get numeric ID (irrespective of imaging analysis (tag)) to load VR data
session_id = parse_session_name(sess_id_or_name);

s_behav = load_vr_data(mouse_id, session_id, rec_type=opts.rec_type);
trial_mask = trial_subset_updated.get_mask(s_behav);
[trial_mappings, trial_mask_out] = get_vr_times_for_scans_per_trial(...
    mouse_id, session_id, opts.rec_type, s_behav, trial_mask);
assert(all(trial_mask_out == trial_mask), 'Should have filtered to imaged trials beforehand');

imaged_trials_to_use = trial_subset_updated.get_inds_of_imaged(s_behav);
analyzed_trials_to_use = trial_subset_updated.get_inds_of_analyzed(s_behav);
n_trials = length(imaged_trials_to_use);
assert(length(analyzed_trials_to_use) == n_trials, 'Selected trials not subset of analyzed trials?');

% get cell indices from each cell subset
metadata = load_session_metadata(mouse_id, sess_id_or_name, tag=opts.tag, rec_type=opts.rec_type, uuid=opts.uuid);

n_subsets = numel(opts.cell_subset);
cells_per_subset = zeros(n_subsets, 1);
cell_inds_each = cell(n_subsets, 1);

for kSubs = 1:n_subsets
    this_comps = opts.cell_subset(kSubs).get_inds(metadata);
    cells_per_subset(kSubs) = length(this_comps);
    cell_inds_each{kSubs} = this_comps(:);
end

cell_inds = cell2mat(cell_inds_each);

% load image data for needed cells and trials
fluor = load_activity(mouse_id, sess_id_or_name, opts.fluor_var, cell_inds, ...
    tag=opts.tag, rec_type=opts.rec_type, uuid=opts.uuid, trial_inds=analyzed_trials_to_use);

if nargout > 1
    % do interpolation to VR frames
    cell_info = metadata.cells(cell_inds, :);
    frames = cell(size(fluor));
    [~, scans_dir] = get_data_dirs(mouse_id, opts.rec_type);
    frames_per_trial = metadata.trials.n_frames;
    
    for kT = 1:n_trials
        scan_file = fullfile(scans_dir, sprintf('%s_%03d_%03d.mat', ...
            mouse_id, session_id, imaged_trials_to_use(kT) - 1));  % 0-based
        n_scans = frames_per_trial(analyzed_trials_to_use(kT));
        scans = get_fractional_scans_for_rois(cell_info.com_y, cell_info.com_z, scan_file, n_scans);
        mapping = trial_mappings(kT);
        frames{kT} = mapping.scan2frame(scans);
    end
end

end