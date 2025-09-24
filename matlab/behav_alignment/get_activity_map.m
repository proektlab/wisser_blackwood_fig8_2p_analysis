function [mean_dffs, bin_edges, n_per_subset, cell_sort_inds] = get_activity_map(...
    mouse_id, sess_id, variable, opts, heatmap_opts)
% Return a heatmap of each neuron's firing rate as a function of some variable in a single session
% mean_dffs: the heatmap (cells x n_bins)
% bin_edges: histogram bin edges (1xn_bins+1)
% n_per_subset: (numel(cell_subset)x1) vector of how many cells are in each cell subset
%   (mean_dffs contains data from all cell subsets concatenated along the y-axis)
% cell_sort_inds: indices to rearrange cells from each cell subset for sorting (just 1:n_cells
%   for each if sort is false). If cell_subset is non-scalar, this is a (numel(cell_subset)x1) cell.
%
% See also: plot_activity_map.m

arguments
    mouse_id (1,1) string
    sess_id (1,1) double {mustBeInteger}
    variable (1,1) variables.Variable
    opts.tag (1,1) string = ""
    opts.rec_type (1,1) string = "learning_ppc"
    opts.uuid string {mustBeScalarOrEmpty} = []
    opts.fluor_var (1,1) string = "C"
    opts.trial_subset (1,1) trial_subsets.TrialSubset = trial_subsets.All
    opts.cell_subset cell_subsets.CellSubset = cell_subsets.Accepted 
        % can be non-scalar to include multiple subsets & sort by each individually
    heatmap_opts.n_bins (1,1) double {mustBeInteger} = 250
    heatmap_opts.xscale (1,1) string {mustBeMember(heatmap_opts.xscale, ["linear", "log"])} = "linear"
    heatmap_opts.normalize (1,1) string = "max"  % whether to normalize each row so that maximum is 1
        % other values are "none", "sum" (normalize so sum = 1)
    heatmap_opts.sort (1,1) logical = true  % whether to sort rows by peak value
    heatmap_opts.shuffle (1,1) logical = false
end


optcell = namedargs2cell(opts);
[masked_fluor, var_vals, n_per_subset] = get_activity_and_variable(mouse_id, sess_id, variable, optcell{:});
n_cells = sum(n_per_subset);

if heatmap_opts.shuffle
    for kC = 1:n_cells
        var_vals(kC, :) = var_vals(kC, randperm(n_time));
    end
end

if heatmap_opts.xscale == "log"
    var_vals = log(var_vals);
end
[bin_assgn, bin_edges] = discretize(var_vals, heatmap_opts.n_bins);
if heatmap_opts.xscale == "log"
    bin_edges = exp(bin_edges);
end

mean_dffs = nan(n_cells, heatmap_opts.n_bins);
for kC = 1:n_cells
    mean_dffs(kC, :) = arrayfun(@(kB) mean(masked_fluor(kC, bin_assgn(kC, :) == kB)), 1:heatmap_opts.n_bins);
end

[maxvals, maxind] = max(mean_dffs, [], 2, "omitmissing");

if heatmap_opts.sort
    % sort by peak value (individually for each cell subset)
    cell_sort_inds = cell(size(n_per_subset));
    for kSubs = 1:length(n_per_subset)
        subs_start = sum(n_per_subset(1:kSubs-1)) + 1;
        subs_end = sum(n_per_subset(1:kSubs));
        subs_inds = subs_start:subs_end;

        [~, sortind] = sort(maxind(subs_inds), 1, "descend");
        mean_dffs(subs_inds, :) = mean_dffs(subs_inds(sortind), :);
        maxvals(subs_inds) = maxvals(subs_inds(sortind));
        cell_sort_inds{kSubs} = sortind;
    end
else
    cell_sort_inds = arrayfun(@(n) 1:n, n_per_subset, 'uni', false);
end

if isscalar(cell_sort_inds)
    cell_sort_inds = cell_sort_inds{1};
end

switch heatmap_opts.normalize
    case "max"
        minvals = min(mean_dffs, [], 2, "omitmissing");
        mean_dffs = mean_dffs - minvals;
        mean_dffs = mean_dffs ./ (maxvals - minvals);
    case "sum"
        minvals = min(mean_dffs, [], 2, "omitmissing");
        mean_dffs = mean_dffs - minvals;
        mean_dffs = mean_dffs ./ sum(mean_dffs, 2);
    case "none"
    otherwise
        error('Unknown value for normalize');
end

end
