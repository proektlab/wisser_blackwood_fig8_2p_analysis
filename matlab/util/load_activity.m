function activity = load_activity(mouse_id, session_id_or_name, fluor_var, cell_filter, opts)
% get the calcium activity data for a given mouse, session, tag, and recording type.
% if trial_inds is passed, returns a 1 x n_trials cell, else just an n_cells x time matrix.

arguments
    mouse_id (1,1) string
    session_id_or_name {mustBeA(session_id_or_name, ["string", "char", "double"])}
    fluor_var (1,:) char = 'C'  % for some reason matfile objects do not like strings
    cell_filter = cell_subsets.All  % intentionallly not converting numeric or logical vectors
    opts.tag (1,1) string = ""
    opts.rec_type (1,1) string = "learning_ppc"
    opts.uuid string {mustBeScalarOrEmpty} = []
    opts.trial_inds {mustBePosIntOrAll} = "all"
end

if isempty(opts.uuid)
    % ensure UUID used for this and load_session_metadata is consistent
    opts.uuid = get_latest_exported_cnmf_uuid(mouse_id, session_id_or_name, tag=opts.tag, ...
        rec_type=opts.rec_type);
end

[~, ~, export_dir] = get_data_dirs(mouse_id, opts.rec_type);
activity_filename = build_celldata_filename(mouse_id, session_id_or_name, "activity", tag=opts.tag, uuid=opts.uuid);
celldata_file = fullfile(export_dir, activity_filename);

if isa(cell_filter, "cell_subsets.All") && opts.trial_inds == "all"
    % bypass get_inds and just get the whole variable
    activity_s = load(celldata_file, fluor_var);
    activity = activity_s.(fluor_var);
else
    % load cell data at specific indices
    metadata = load_session_metadata(mouse_id, session_id_or_name, tag=opts.tag, ...
        rec_type=opts.rec_type, uuid=opts.uuid);

    if isa(cell_filter, "cell_subsets.CellSubset")
        cell_inds = cell_filter.get_inds(metadata);
    elseif islogical(cell_filter)
        cell_inds = find(cell_filter);
    else
        cell_inds = cell_filter;
    end
    
    activity_mfile = matfile(celldata_file);

    if strcmp(opts.trial_inds, "all")
        activity = activity_mfile.(fluor_var);
        activity = activity(cell_inds, :);
    else
        % build cell of each requested trial
        trial_ends = cumsum(metadata.trials.n_frames);
        trial_starts = trial_ends - metadata.trials.n_frames + 1;

        activity = cell(size(opts.trial_inds));
        for kT = 1:numel(opts.trial_inds)
            trial = opts.trial_inds(kT);
            sample_inds = trial_starts(trial):trial_ends(trial);
            % 8/5/25 EB verified this is much faster than loading each cell individually
            trial_all_cells = activity_mfile.(fluor_var)(:, sample_inds);
            activity{kT} = trial_all_cells(cell_inds, :);
        end
    end
end

end

function mustBePosIntOrAll(val)
try
    try
        mustBeInteger(val);
        mustBePositive(val);
    catch
        val = string(val);
        mustBeMember(val, "all");
    end
catch
    msg = 'Value must be an array of positive integers or the string "all"';
    throwAsCaller(MException('validators:mustBePosIntVecOrAll', msg));
end
end