mouse_id = "517";
grouptag = "18and38";
n_cells = 10;
n_seconds = 120;
k_plane = 2;
fluor_var = "F_dff_denoised";

% SET TO PATH TO PYTHON ENVIRONMENT WITH PANDAS (similar to example below)
python_path = getenv('FIGURE8_PYTHON_PATH');
if isempty(python_path)
    python_path = 'C:\Users\ethan\AppData\Local\miniforge3\envs\mesviz\python';
end
check_python_environment('import pandas', python_path);

% SET TO ACTUAL FIGURE8 DATA PATH (or set environment variable FIGURE8_ROOT_DATA_PATH):
root_dir = getenv('FIGURE8_ROOT_DATA_PATH');
if isempty(root_dir)
    n_levels = 3;
    path = mfilename("fullpath");
    for i = 1:n_levels
        path = fileparts(path);
    end
    root_dir = fullfile(path, 'Figure8');
end

root_data_dir(root_dir);

%% Load multisession data
s_multisess = load_multisession_data(mouse_id, grouptag);

%% Pick cells to plot

% cell selection: top 10 mean df/f among cells accepted in both sessions and on the middle plane
subset = multisession_cell_subsets.TopNAvg(n_cells, 'mean_dff', ...
    of=multisession_cell_subsets.All(cell_subsets.Accepted & cell_subsets.NthPlane(k_plane)));

% translate from union cell IDs to IDs for each individual cession
[matched_cell_subsets, ~, union_inds] = subset.get_inds(s_multisess);
% matched_cell_subsets(N).CustomInds gives the ordered list of cell indices to use for the Nth
% session (1-based, so subtract 1 for use in Python).

% print union cell IDs to use for getting thumbnails
fprintf('Union cell ids in use (1-based):\n'); 
disp(union_inds);

%% Plot fluoresence against task data for each session
sessions = s_multisess.sessions.sess_id;

trial_subset = trial_subsets.ToNSeconds(n_seconds, ...
    of=trial_subsets.CustomSet(30:60) & trial_subsets.GoodQuality & trial_subsets.Imaged);

vars_to_plot = variables.YVel;

shaded_vars = [
    variables.EventOn(eventLine.Reward)
    variables.EventOn(eventLine.Punishment)
    ];

shaded_colors = {'g', 'r'};

bg_var = variables.YPosFromCue(range=[-inf, 0], reversed=true);
bg_cmap = white_gradient([0.5, 0.5, 1], direction="decreasing");

trace_spacing = 1.8;  % set explicitly to ensure traces are on the same scale

for kS = 1:length(sessions)
    uuid = s_multisess.sessions.cnmf_uuid(kS);
    hs = plot_activity_against_variables(mouse_id, sessions(kS), vars_to_plot, uuid=uuid, ...
        fluor_var=fluor_var, trial_subset=trial_subset, cell_subset=matched_cell_subsets(kS), ...
        binary_vars=shaded_vars, binary_var_colors=shaded_colors, ...
        background_var=bg_var, background_cmap=bg_cmap, trace_spacing=trace_spacing);
    
    set(hs, 'FontSize', 12);
    ylabel(hs(1), caiman_var_description(fluor_var, use_tex=true));
    yticks(hs(1), []);
    set(hs(1), 'CLim', [0, 300]);
    title(hs(1), sprintf('Session %d, %s', sessions(kS), trial_subset.Name));
    cb = findobj(hs(1).Parent, 'type', 'colorbar');
    cb.Direction = 'reverse';
    cb.Box = 'off';
    cb.TickLength = 0;
    scalebar(hs(1), 'y', 'Location', 'southeast', ...
        'ScalebarLength', 100, 'UnitLabel', sprintf('%% \n\\DeltaF/F'), 'ConversionFactor', 0.01);

    yticks(hs(2), [0, 100]);
    ylim(hs(2), [-25, 150]);

    set(gcf, 'Renderer', 'painters');

    % Just print which trials were left cue vs. right and add to plot manually
    correct_incorrect = get_variable(mouse_id, sessions(kS), variables.Correct, trial_subset=trial_subset);
    correct_incorrect = cellfun(@mean, correct_incorrect);
    right_left = get_variable(mouse_id, sessions(kS), variables.CueDirection, trial_subset=trial_subset);
    right_left = cellfun(@mean, right_left);
    fprintf('Session %d:\n', sessions(kS));
    fprintf('Correct/incorrect: ');
    disp(correct_incorrect);
    fprintf('Right/left: ');
    disp(right_left);
end

%% Make side-by-side heatmaps of activity as a function of trial time for matched and unmatched cells

subset_inclusive = multisession_cell_subsets.Any(cell_subsets.Accepted);
[matched_subsets, unmatched_subsets] = subset_inclusive.get_inds(s_multisess);

% make heatmap for first session
sessions = s_multisess.sessions.sess_id;  % no tags here
uuids = s_multisess.sessions.cnmf_uuid;

variable = variables.TimeFromEnd(time_range=[-6, 0]);
trial_subset = trial_subsets.GoodQuality & trial_subsets.Imaged;
n_bins = 50;

[map_sess1, bin_edges_sess1, ~, cell_sort_inds] = get_activity_map(...
    mouse_id, sessions(1), variable, uuid=uuids(1), fluor_var=fluor_var, ...
    trial_subset=trial_subset, cell_subset=matched_subsets(1), n_bins=n_bins);

% sort matched cells in 2nd session based on activity map of first session
metadata_2 = load_session_metadata(mouse_id, sessions(2), uuid=uuids(2));
matched_inds_2 = matched_subsets(2).get_inds(metadata_2);
matched_subsets(2) = cell_subsets.CustomSet(matched_inds_2(cell_sort_inds), matched_subsets(2).Name);

% make figure
figure;
tl = tiledlayout(2, 2, TileSpacing='compact', Padding='compact');
hs = gobjects(2, 2);

for kM = 1:2
    if kM == 1
        subsets = matched_subsets;
        sort = false;
    else
        subsets = unmatched_subsets;
        sort = true;
    end

    for kS = 1:2
        hs(kM, kS) = nexttile;
        if kS == 1 && kM == 1
            map = map_sess1;
            edges = bin_edges_sess1;
        else
            map = [];
            edges = [];
        end

        mean_dffs = plot_activity_map(...
            mouse_id, sessions(kS), variable, uuid=uuids(kS), fluor_var=fluor_var, ...
            trial_subset=trial_subset, cell_subset=subsets(kS), n_bins=n_bins, sort=sort, ...
            ax=hs(kM, kS), map=map, edges=edges);

        [y, x] = size(mean_dffs);
        pbaspect(hs(kM, kS), [x, y/3, 1]);
    end
end

set(gcf, 'Renderer', 'Painters');