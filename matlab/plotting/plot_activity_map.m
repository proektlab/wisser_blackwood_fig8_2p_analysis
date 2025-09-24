function mean_dffs = plot_activity_map(mouse_id, sess_id, variable, opts, plot_opts)
% Plot heatmap of each neuron's firing rate as a function of some variable in a single session

arguments
    mouse_id (1,1) string
    sess_id (1,1) double {mustBeInteger}
    variable (1,1) variables.Variable
    opts.rec_type (1,1) string = "learning_ppc"
    opts.uuid string {mustBeScalarOrEmpty} = []
    opts.fluor_var (1,1) string = "C"
    opts.trial_subset (1,1) trial_subsets.TrialSubset = trial_subsets.All
    opts.cell_subset cell_subsets.CellSubset = cell_subsets.Accepted 
        % can be non-scalar to include multiple subsets & sort by each individually
    opts.n_bins (1,1) double {mustBeInteger} = 250
    opts.xscale (1,1) string {mustBeMember(opts.xscale, ["linear", "log"])} = "linear"
    opts.normalize (1,1) string = "max"  % whether to normalize each row so that maximum is 1
        % other values are "none", "sum" (normalize so sum = 1)
    opts.sort (1,1) logical = true  % whether to sort rows by peak value
    opts.shuffle (1,1) logical = false
    plot_opts.ax = []
    plot_opts.map double = []  % pre-computed map to just plot
    plot_opts.edges (1,:) double = []  % bin edges for pre-computed map
    plot_opts.n_per_subset (:,1) double {mustBeInteger} = double.empty(0, 1)
end

if isempty(plot_opts.map)
    optcell = namedargs2cell(opts);
    [mean_dffs, edges, n_per_subset] = get_activity_map(mouse_id, sess_id, variable, optcell{:});
else
    mean_dffs = plot_opts.map;
    assert(~isempty(plot_opts.edges), 'edges must be provided if passing in an activity map');
    edges = plot_opts.edges;
    if isempty(plot_opts.n_per_subset)
        if isscalar(opts.cell_subset)
            plot_opts.n_per_subset = size(mean_dffs, 1);
        else
            error('n_per_subset must be provided if passing in an activity map with >1 cell subset');
        end
    end
    n_per_subset = plot_opts.n_per_subset;
end

switch opts.normalize
    case "none"
        plot_type = caiman_var_description(opts.fluor_var);
    case "max"
        plot_type = "normalized " + caiman_var_description(opts.fluor_var);
    case "sum"
        plot_type = "pmf-normalized " + caiman_var_description(opts.fluor_var);
end

bin_centers = (edges(1:end-1) + edges(2:end)) ./ 2;

if isempty(plot_opts.ax)
    figure;
    ax = axes;
else
    ax = plot_opts.ax;
    axes(ax);
end

logx = opts.xscale == "log";
sanePColor(bin_centers, 1:size(mean_dffs, 1), mean_dffs, logx, false);
ax.XScale = opts.xscale;
ax.YDir = "reverse";

corr_label = variable.get_label();
if opts.shuffle
    corr_label = corr_label + " (SHUFFLED)";
end
xlabel(ax, corr_label);

cell_label = join(arrayfun(@(subs) subs.Name, opts.cell_subset), "/");
ylabel(ax, cell_label);
title(ax, sprintf('%s/%d, %s trials', mouse_id, sess_id, opts.trial_subset.Name));
cb = colorbar(ax);
cb.Label.String = plot_type;

if ~isscalar(n_per_subset)
    % plot subset dividers
    subset_dividers = cumsum(n_per_subset(1:end-1)) + 0.5;
    hold(ax, 'on');
    for kD = 1:length(subset_dividers)
        div_y = subset_dividers(kD);
        plot(ax, [edges(1), edges(end)], [div_y, div_y], 'w', 'LineWidth', 2);
    end
end

end
