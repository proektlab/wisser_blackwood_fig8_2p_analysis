function [activity, samples_per_trial] = load_concat_activity(mouse_id, sess_ids_or_names, opts)
% Convenience function to load and concatenate fluoresence activity from 1 or more sessions of a
% single mouse. If loading multiple sessions, sess_id must be a numeric array
% and cell_subset can either be a MultisessionCellSubset (in which case the grouptag must be
% correct) or an array of CellSubsets for each session that have already been computed (in which
% case it must be the same size as sess_ids and the number of cells must be the same).
% Note that the interpretation of an array of CellSubsets is different from in load_activity.
% tag and uuid may also be specified as arrays to apply to each session individually.
% 
% Returns:
%   activity: The concatenated activity (cells x samples)
%   samples_per_trial: vector of how to break sample axis into trials

arguments
    mouse_id (1,1) string  % Which mouse to use
    sess_ids_or_names {mustBeA(sess_ids_or_names, ["string", "double"])}  % 1 or more sessions to load data from
    opts.trial_subset (1,1) trial_subsets.TrialSubset = trial_subsets.All % trial types to load data from
    opts.tags string = repmat("", size(sess_ids_or_names))  % must be same size as sess_ids
    opts.rec_type (1,1) string = "learning_ppc"
    opts.fluor_var (1,1) string = "F_dff_denoised"
    opts.cell_subset {mustBeA(opts.cell_subset, ["multisession_cell_subsets.MultisessionCellSubset", ...
        "cell_subsets.CellSubset"])} = cell_subsets.Accepted
        % if passing an array of CellSubsets, they should match across sessions
        % (i.e. have already been derived from a MultisessionCellSubset).
    opts.grouptag (1,1) string = ""  % for loading if using a MultisessionCellSubset
    opts.uuid string = []  % if nonempty and nonscalar, must have same size as sess_ids.
end

% validate types/sizes
if isa(opts.cell_subset, 'multisession_cell_subsets.MultisessionCellSubset')
    % load multisession data to get individual session subsets of matching cells
    ms_data = load_multisession_data(mouse_id, opts.grouptag, rec_type=opts.rec_type);
    session_cells = opts.cell_subset.get_inds(ms_data, sessions=sess_ids_or_names, session_tags=opts.tags);
else
    session_cells = opts.cell_subset;
    if numel(session_cells) ~= numel(sess_ids_or_names)
        error('Length of explicitly provided session subsets must equal number of sessions');
    end
end

fluor_per_sess = cell(1, numel(sess_ids_or_names));
samples_per_trial = cell(1, numel(sess_ids_or_names));

for kS = 1:numel(sess_ids_or_names)    
    if ~isempty(opts.uuid) && ~isscalar(opts.uuid)
        uuid = opts.uuid(kS);
    else
        uuid = opts.uuid;
    end

    tag = opts.tags(kS);

    fluor = get_activity_per_trial(mouse_id, sess_ids_or_names(kS), tag=tag, rec_type=opts.rec_type, ...
        fluor_var=opts.fluor_var, cell_subset=session_cells(kS), uuid=uuid, trial_subset=opts.trial_subset);
    
    if size(fluor, 2) == 0
        % load session metadata to get correct empty size
        metadata = load_session_metadata(mouse_id, sess_ids_or_names(kS), tag=tag, ...
            rec_type=opts.rec_type, uuid=uuid);
        cell_inds = session_cells(kS).get_inds(metadata);
        fluor_per_sess{kS} = zeros(length(cell_inds), 0);
        samples_per_trial{kS} = zeros(1, 0);
    else
        samples_per_trial{kS} = cellfun('size', fluor, 2);
        fluor_per_sess{kS} = cell2mat(fluor);  % cells x samples
    end
end

samples_per_trial = cell2mat(samples_per_trial);
activity = cell2mat(fluor_per_sess);

end
