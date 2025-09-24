function [fluor, scan_bounds, cell_times, cells_per_subset, trial_subset_updated] = ...
    get_activity_aligned_to_time(mouse_id, sess_id_or_name, load_opts, time_opts)
% Load 2P activity aligned to cue or trial start time, without interpolating.
% This differs from get_activity_and_variable with a time variable in that it takes into account
% cases where the nominal scan closest to the reference point differs from one cell to another
% (e.g., the scan closest to the cue may be N for a cell on the bottom plane, but N+1 for a cell
% on the top plane, where the actual image indices these correspond to are 
% N*n_planes and % N*n_planes+1).
%
% Outputs:
%   - fluor: n_neurons x n_scans x n_trials matrix of fluoresence values
%       This may include nans when there is no scan aligned to requested times for some cells.
%       The time axis of the returned matrix is long enough to include all scans that fall within the 
%       given time range for any of the cells, but trimmed of times with no scans for any cell.
%   - scan_bounds: [min_scan, max_scan] where max_scan-min_scan + 1 = n_scans and the values are
%       the offsets relative to the alignment point (rounded to nearest integer)
%   - cell_times: n_neurons x n_scans x n_trials matrix of actual times relative to alignment point
%       of scans for each neuron in each trial.
%   - cells_per_subset: like for get_activity_and_variable, how to break up the rows of fluor
%       to obtain groups of cells if cell_subset is nonscalar
%   - trial_subset_updated: same as for get_activity_per_trial

arguments
    mouse_id (1,1) string
    sess_id_or_name {mustBeA(sess_id_or_name, ["string", "char", "double"])}

    load_opts.tag (1,1) string = ""
    load_opts.rec_type (1,1) string = "learning_ppc"
    load_opts.fluor_var (1,1) string = "F_dff_denoised"
    load_opts.uuid string {mustBeScalarOrEmpty} = []
    load_opts.trial_subset (1,1) trial_subsets.TrialSubset = trial_subsets.All
    load_opts.cell_subset cell_subsets.CellSubset = cell_subsets.Accepted

    time_opts.alignment (1,1) string {mustBeMember(time_opts.alignment, ["start", "cue"])}
    time_opts.time_range (1,2) double  % range in seconds relative to alignment point
end

% first load all the data & time variable
if time_opts.alignment == "start"
    time_var = variables.TimeFromStart;
else
    assert(time_opts.alignment == "cue", "Unrecognized value for alignment");
    time_var = variables.TimeFromCue;
end

load_optcell = namedargs2cell(load_opts);
[fluor_cat, time_cat, cells_per_subset, scans_per_trial, trial_subset_updated] = ...
    get_activity_and_variable(mouse_id, sess_id_or_name, time_var, ...
    load_optcell{:}, use_average_scan_time=false);

% break up into trials and select scans for each trial
n_cells = size(fluor_cat, 1);
n_trials = length(scans_per_trial);
fluor_pertrial = mat2cell(fluor_cat, n_cells, scans_per_trial);
time_pertrial = mat2cell(time_cat, n_cells, scans_per_trial);

% to populate in loop:
scan_bounds_pertrial = nan(n_trials, 2);  % trimmed scan bounds for each trial
trimmed_fluor = cell(size(fluor_pertrial));
trimmed_time = cell(size(fluor_pertrial));

for kT = 1:n_trials
    % identify alignment point and shift/trim individual cell traces to align
    times = time_pertrial{kT};

    % find range of indices to consider for each cell
    first_scan_inds = arrayfun(@(kcell) find(times(kcell, :) >= time_opts.time_range(1), 1), ...
        1:n_cells, 'uni', false);
    last_scan_inds = arrayfun(@(kcell) find(times(kcell, :) <= time_opts.time_range(2), 1, 'last'), ...
        1:n_cells, 'uni', false);
    no_scans = cellfun('isempty', first_scan_inds) | cellfun('isempty', last_scan_inds);
    if all(no_scans)
        continue  % leave bounds as nan, will deal with later
    end

    valid_cells = find(~no_scans);
    first_scan_inds = cell2mat(first_scan_inds(valid_cells));
    last_scan_inds = cell2mat(last_scan_inds(valid_cells));
    scans_per_cell = last_scan_inds - first_scan_inds + 1;

    % find scan #s relative to alignment point
    % use linear extrapolation so it works even if the alignment time isn't included
    alignment_inds = arrayfun(...  index within each valid cell closest to 0 (could be out of range)
        @(kC) round(interp1(times(kC, :), 1:size(times, 2), 0, "linear", "extrap")), valid_cells);

    % update bounds of scans used on this trial and to use overall
    relscan_ranges = [first_scan_inds; last_scan_inds] - alignment_inds;  % 2 x length(valid_cells)
    scan_bounds_pertrial(kT, 1) = min(relscan_ranges(1, :));
    scan_bounds_pertrial(kT, 2) = max(relscan_ranges(2, :));
    n_scans = diff(scan_bounds_pertrial(kT, :)) + 1;

    % select data corresponding to these bounds
    trimmed_fluor{kT} = nan(n_cells, n_scans);
    trimmed_time{kT} = nan(n_cells, n_scans);
    offsets = relscan_ranges(1, :) - scan_bounds_pertrial(kT, 1);
    for kC_ofvalid = 1:length(valid_cells)
        kC = valid_cells(kC_ofvalid);

        this_fluor = fluor_pertrial{kT}(kC, first_scan_inds(kC_ofvalid):last_scan_inds(kC_ofvalid));
        trimmed_fluor{kT}(kC, offsets(kC_ofvalid) + (1:scans_per_cell(kC_ofvalid))) = this_fluor;

        this_time = time_pertrial{kT}(kC, first_scan_inds(kC_ofvalid):last_scan_inds(kC_ofvalid));
        trimmed_time{kT}(kC, offsets(kC_ofvalid) + (1:scans_per_cell(kC_ofvalid))) = this_time;
    end
end 

if any(all(isnan(scan_bounds_pertrial), 1))
    % can't return any real data
    fluor = zeros(n_cells, 0, n_trials);
    cell_times = zeros(n_cells, 0, n_trials);
    scan_bounds = [1, 0]; % length = 0
    return;
end

scan_bounds = [...
    min(scan_bounds_pertrial(:, 1), [], "omitmissing"), ...
    max(scan_bounds_pertrial(:, 2), [], "omitmissing")];
n_scans_final = diff(scan_bounds) + 1;

% expand start and end of trimmed_fluor as needed
for kT = 1:n_trials
    if any(isnan(scan_bounds_pertrial(kT, :)))
        trimmed_fluor{kT} = nan(n_cells, n_scans_final);
        trimmed_time{kT} = nan(n_cells, n_scans_final);
    else
        trimmed_fluor{kT} = [...
            nan(n_cells, scan_bounds_pertrial(kT, 1) - scan_bounds(1)), ...
            trimmed_fluor{kT}, ...
            nan(n_cells, scan_bounds(2) - scan_bounds_pertrial(kT, 2))];

        trimmed_time{kT} = [...
            nan(n_cells, scan_bounds_pertrial(kT, 1) - scan_bounds(1)), ...
            trimmed_time{kT}, ...
            nan(n_cells, scan_bounds(2) - scan_bounds_pertrial(kT, 2))];
    end
end

fluor = cat(3, trimmed_fluor{:});
cell_times = cat(3, trimmed_time{:});

end