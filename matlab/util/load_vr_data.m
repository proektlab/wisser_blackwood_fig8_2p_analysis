function vr_data = load_vr_data(mouse_id, sess_id_or_name, opts)
% get the concatenated VR data for the given mouse/session (as a scalar struct)
arguments
    mouse_id (1,1) string
    sess_id_or_name {mustBeA(sess_id_or_name, ["string", "char", "double"])}
    opts.rec_type (1,1) string = "learning_ppc"
end

% get numeric ID (irrespective of imaging analysis (tag)) to load VR data
session_id = parse_session_name(sess_id_or_name);

vr_data_dir = get_data_dirs(mouse_id, opts.rec_type);

% priority list of which virmen data filename to use
possible_filenames = [
    "imaged_sessions.mat", ...
    "cat_results_including_bad_lickometer.mat", ...
    "imaged_sessions_good_licks_only.mat", ...
    "cat_results.mat"
    ];
vr_file = [];
for filename = possible_filenames
    if exist(fullfile(vr_data_dir, filename), 'file')
        vr_file = fullfile(vr_data_dir, filename);
        break
    end
end
if isempty(vr_file)
    error('Concatenated results file not found - use filter_and_concat_sessions');
end

% find result corresponding to the requested imaging session and load
vr_matfile = matfile(vr_file);
session_key = vr_matfile.session_key;
this_sess_ind = find(session_key.ImagingSessId == session_id);
assert(isscalar(this_sess_ind), 'Behavioral results not found for session %d', session_id);
vr_data = vr_matfile.concatenated_results(this_sess_ind, 1);

end