function hs = plot_activity_against_variables(mouse_id, sess_id_or_name, vars, opts)
% Make a figure consisting of a vertical stack of calcium traces
% above a series of subplots of behavioral variables aligned in time.
%
% If binary_vars are provided, the given variables will be cast to logical and 
% plotted on top of the activity plot as vertical colored bands. The colors can be controlled
% by setting binary_var_colors to a vector of the same length.
%
% If background_var is provided, this one variable is used to color the background of the plot,
% using the colormap given in background_cmap.

arguments
    mouse_id (1,1) string
    sess_id_or_name {mustBeA(sess_id_or_name, ["string", "char", "double"])}
    vars variables.Variable
    opts.rec_type (1,1) string = "learning_ppc"
    opts.uuid string {mustBeScalarOrEmpty} = []
    opts.fluor_var (1,1) string = "F_dff"
    opts.trial_subset (1,1) trial_subsets.TrialSubset
    opts.cell_subset (1,1) cell_subsets.CellSubset
    opts.trace_spacing double {mustBeScalarOrEmpty} = []
    opts.var_colors = repmat("k", size(vars))
    opts.binary_vars variables.Variable = variables.Variable.empty
    opts.binary_var_colors = {}
    opts.binary_var_alpha (1,1) double = 0.3
    opts.background_var variables.Variable {mustBeScalarOrEmpty} = variables.Variable.empty
    opts.background_cmap (:,3) double = white_gradient([0.5, 0.5, 1]);  % gradient to half-saturated blue
end

opts.var_colors = color2rgb(opts.var_colors);
opts.binary_var_colors = color2rgb(opts.binary_var_colors);

if ~isempty(opts.var_colors) && size(opts.var_colors, 1) < numel(vars)
    error('Not enough colors given for variables');
end

if ~isempty(opts.binary_var_colors) && size(opts.binary_var_colors, 1) < numel(opts.binary_vars)
    error('Not enough colors given for binary variables');
end

[fluor, fluor_frames, ~, ~, trial_subset] = get_activity_per_trial(mouse_id, sess_id_or_name, fluor_var=opts.fluor_var, ...
    rec_type=opts.rec_type, trial_subset=opts.trial_subset, cell_subset=opts.cell_subset, uuid=opts.uuid);

% use updated trial_subset (taking imaged trials into account) below
all_vars = [variables.TimeFromStart; vars(:); opts.binary_vars(:); opts.background_var];
[all_var_vals, all_var_frames] = get_variable(mouse_id, sess_id_or_name, all_vars, ...
    rec_type=opts.rec_type, trial_subset=trial_subset);

times = all_var_vals(1,:);
timestamp_frames = all_var_frames(1,:);

var_vals = all_var_vals(2:end, :);
var_frames = all_var_frames(2:end, :);

n_trials = length(fluor);
n_cells = size(fluor{1}, 1);
n_behav = size(var_vals, 1);
n_behav_plots = numel(vars);

% use trial frame after imaging stopped or last trial frame as max frame for each trial
max_frames = nan(size(timestamp_frames));
for kT = 1:n_trials
    last_imaging_frame = max(fluor_frames{kT}, [], "all");
    if timestamp_frames{kT}(end) > last_imaging_frame
        max_frames(kT) = timestamp_frames{kT}(find(timestamp_frames{kT} >= last_imaging_frame, 1));
    else
        max_frames(kT) = timestamp_frames{kT}(end);
    end
end

mean_dt = mean(cellfun(@(t) mean(diff(t)), times));  % get a fake dt to use for separating trials
frame_mask = arrayfun(@(tf, maxf) tf{1} <= maxf, timestamp_frames, max_frames, 'uni', false);
frame_offset = [0, cumsum(max_frames(1:end-1))];
time_offset = zeros(size(frame_offset));

times_continuous = cell(numel(times), 1);
frames_continuous = cell(numel(times), 1);
for kT = 1:n_trials
    if kT > 1
        time_offset(kT) = times_continuous{kT-1}(end) + mean_dt;
    else
        time_offset(kT) = 0;
    end
    times_continuous{kT} = times{kT}(frame_mask{kT}) + time_offset(kT);
    frames_continuous{kT} = timestamp_frames{kT}(frame_mask{kT}) + frame_offset(kT);
end
times_cat = cell2mat(times_continuous);
frames_cat = cell2mat(frames_continuous);

% select data only during VR trials and map frames to seconds
fluor_mask = arrayfun(@(ff, maxf) all(ff{1} >= 1 & ff{1} <= maxf, 1), ...
    fluor_frames, max_frames, 'uni', false);
fluor_masked = cellfun(@(f, mask) f(:, mask), fluor, fluor_mask, 'uni', false);
fluor_cat = cell2mat(fluor_masked);

fluor_frames_continuous = arrayfun(@(ff, mask, offset) ff{1}(:, mask{1}) + offset, ...
    fluor_frames, fluor_mask, frame_offset, 'uni', false);
fluor_times = cellfun(@(ffc) interp1(frames_cat, times_cat, ffc), ...
    fluor_frames_continuous, 'uni', false);

% select data for behavioral variables
var_vals_masked = cell(n_behav, n_trials);
var_times = cell(n_behav, n_trials);

for kV = 1:n_behav
    for kT = 1:n_trials
        var_mask = var_frames{kV, kT} >= 1 & var_frames{kV, kT} <= max_frames(kT);
        var_vals_masked{kV, kT} = var_vals{kV, kT}(var_mask);
        var_frames_continuous = var_frames{kV, kT}(var_mask) + frame_offset(kT);
        var_times{kV, kT} = interp1(frames_cat, times_cat, var_frames_continuous);
    end
end

% separate out binary/shaded variables
bin_var_vals_masked = var_vals_masked(numel(vars)+1:end, :);
var_vals_masked = var_vals_masked(1:numel(vars), :);

bin_var_times = var_times(numel(vars)+1:end, :);
var_times = var_times(1:numel(vars), :);

if ~isempty(opts.background_var)
    bg_var_vals_masked = bin_var_vals_masked(end, :);
    bin_var_vals_masked = bin_var_vals_masked(1:end-1, :);

    bg_var_times = bin_var_times(end, :);
    bin_var_times = bin_var_times(1:end-1, :);
end

% make plot
n_rows = ceil(n_cells / 2) + n_behav_plots;
figure;
tiledlayout(n_rows, 1, TileSpacing="compact", Padding="compact");

h_cells = nexttile([ceil(n_cells / 2), 1]);
hold on;

% plot cells all on one set of axes, offset by an equal amount
if ~isempty(opts.trace_spacing)
    offset = opts.trace_spacing;
else
    offset = max(fluor_cat, [], "all") - min(fluor_cat, [], "all");
end
offsets = 0:-offset:-offset*(n_cells-1);
ylims = [offsets(end) - offset, offsets(1) + offset];

% start with background
if ~isempty(opts.background_var)
    colormap(opts.background_cmap);
    for kT = 1:n_trials
        vals = bg_var_vals_masked{kT}(:);
        times = bg_var_times{kT}(:);
        xs = [times; times(end:-1:1)];
        ys = [repelem(ylims', [length(vals), length(vals)])];
        cs = [vals; vals(end:-1:1)];
        patch(xs, ys, cs, 'LineStyle', 'none', 'HandleVisibility', 'off');
    end

    cb = colorbar(h_cells);
    cb.Label.String = opts.background_var.get_label();
end

for kC = 1:n_cells
    for kT = 1:n_trials
        plot(fluor_times{kT}(kC, :), offsets(kC) + fluor_masked{kT}(kC, :), 'k', ...
            'LineWidth', 1, 'HandleVisibility', 'off');
    end
end

ylim(ylims);
yticks(offsets(end:-1:1));
yticklabels(arrayfun(@string, n_cells:-1:1));
ylabel(opts.cell_subset.Name);

% hide x axis on all but the lowest subplot
xticks([]);

% add binary variable markers
if isempty(opts.binary_var_colors)
    opts.binary_var_colors = lines(numel(opts.binary_vars));
end

hs_bin = gobjects(numel(opts.binary_vars), 1);

for kV = 1:numel(opts.binary_vars)
    h = [];
    for kT = 1:n_trials
        % binarize values and find starts and stops
        vals_binarized = logical(bin_var_vals_masked{kV, kT}(:));
        if ~any(vals_binarized)
            continue
        end

        b_start = diff([false; vals_binarized]) == 1;
        b_end = diff([vals_binarized; false]) == -1;
        start_times = reshape(bin_var_times{kV, kT}(b_start), 1, []);
        end_times = reshape(bin_var_times{kV, kT}(b_end), 1, []);

        % convert to patch
        xs = [start_times; end_times; end_times; start_times];
        ys = repmat(ylims([1; 1; 2; 2]), 1, size(xs, 2));
        h = patch(xs, ys, opts.binary_var_colors(kV, :), 'LineStyle', 'none', ...
            'FaceAlpha', opts.binary_var_alpha, 'HandleVisibility', 'off');
    end

    if ~isempty(h)  % apply to at most one of the plots
        h.HandleVisibility = 'on';
        h.DisplayName = opts.binary_vars(kV).get_label();
        hs_bin(kV) = h;
    end
end

hs_bin = hs_bin(~arrayfun(@(h) isa(h, 'matlab.graphics.GraphicsPlaceholder'), hs_bin));


% behavioral variables
hs_vars = gobjects(1, n_behav_plots);
for kV = 1:n_behav_plots
    hs_vars(kV) = nexttile;
    hold on;
    for kT = 1:n_trials
        plot(var_times{kV, kT}, var_vals_masked{kV, kT}, ...
            'Color', opts.var_colors(kV, :), 'LineWidth', 1, 'HandleVisibility', 'off');
    end
    ylabel(vars(kV).get_label())
    if kV == n_behav_plots
        xlabel('Time (s)');
    else
        xticks([]);
    end
end

% add trial dividers
hs = [h_cells, hs_vars];
h_divider = [];
if n_trials > 1
    divider_times = time_offset(2:end) - mean_dt/2;
    divider_x = repmat(divider_times, 2, 1);
    
    for h = hs
        divider_y = repmat(h.YLim(:), 1, length(divider_times));
        hl = plot(h, divider_x, divider_y, 'k:', 'LineWidth', 1, ...
            'DisplayName', 'Trial boundary', 'HandleVisibility', 'off');
        hl(end).HandleVisibility = 'on';
        h_divider = hl(end);
    end
end

legend(h_cells, [h_divider; hs_bin]);

linkaxes(hs, 'x');
xlim([min(fluor_times{1}(:, 1)), max(fluor_times{end}(:, end))]);

end