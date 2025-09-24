function multisession_data = load_multisession_data(mouse_id, grouptag, opts)
% Load latest multisession data analysis for given mouse with given tag.
% Or, if "before" is given, load the latest results before that date/time.

arguments
    mouse_id (1,1) string
    grouptag (1,1) string = ""
    opts.rec_type (1,1) string = "learning_ppc"
    opts.before (1,1) datetime = NaT
end

check_python_environment('import pandas');
version_check("R2024a", "convert dataframes to tables");

[~, ~, export_dir] = get_data_dirs(mouse_id, opts.rec_type);

% filter based on grouptag and sort by date
date_pattern = "(\d{4}-\d{2}-\d{2}_\d{2}-\d{2}-\d{2})";
if strlength(grouptag) == 0
    filename_pattern = sprintf('%s_multisession_%s.pkl', mouse_id, date_pattern);
else
    filename_pattern = sprintf('%s_multisession_%s_%s.pkl', mouse_id, grouptag, date_pattern);
end

latest_file = get_latest_matching_file(export_dir, filename_pattern, before=opts.before);

try  % try/catch to simulate with... statement
    fh = py.open(fullfile(export_dir, latest_file), 'rb');
    multisession_data_dict = py.pickle.load(fh);
    fh.close()
catch me
    if exist('fh', 'var') && ~fh.closed
        fh.close()
    end
    rethrow(me);
end

% convert from python dict
multisession_data = convert_python_obj(multisession_data_dict);

% convert ids from 0- to 1-based to avoid any confusion
multisession_data.all_cells.union_cell_id = multisession_data.all_cells.union_cell_id + 1;
multisession_data.matchings.union_cell_id = multisession_data.matchings.union_cell_id + 1;
multisession_data.matchings.session_cell_id = multisession_data.matchings.session_cell_id + 1;

% check that we have UUIDs
if ~ismember('cnmf_uuid', multisession_data.sessions.Properties.VariableNames)
    error(['CNMF UUIDs are missing! Cell IDs may not match the latest exported data.', newline, ...
           'Please re-run the registration.'])
end

end