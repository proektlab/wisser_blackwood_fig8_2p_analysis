function metadata = load_session_metadata(mouse_id, session_id_or_name, opts)
% get the metadata for a given mouse, session, tag, and recording type.
% This is the .pkl file that includes information about the recording and each cell,
% but not the calcium fields such as C, S, F_dff etc.

arguments
    mouse_id (1,1) string
    session_id_or_name {mustBeA(session_id_or_name, ["string", "char", "double"])}
    opts.tag (1,1) string = ""
    opts.rec_type (1,1) string = "learning_ppc"
    opts.uuid string {mustBeScalarOrEmpty} = []
end

check_python_environment('import pandas');
version_check("R2024a", "convert dataframes to tables");

if isempty(opts.uuid)
    % ensure UUID used for this and load_activity is consistent
    opts.uuid = get_latest_exported_cnmf_uuid(mouse_id, session_id_or_name, tag=opts.tag, ...
        rec_type=opts.rec_type);
end

[~, ~, export_dir] = get_data_dirs(mouse_id, opts.rec_type);
metadata_filename = build_celldata_filename(mouse_id, session_id_or_name, "metadata", tag=opts.tag, uuid=opts.uuid);
metadata_file = fullfile(export_dir, metadata_filename);

% load data using python
try   % try/catch to simulate with... statement
    fh = py.open(metadata_file, 'rb');
    metadata_dict = py.pickle.load(fh);
    fh.close()
catch me
    if exist('fh', 'var') && ~fh.closed
        fh.close()
    end
    rethrow(me);
end

% convert from python dict
metadata = convert_python_obj(metadata_dict);

% convert ids from 0- to 1-based to avoid any confusion
metadata.cells.cell_id = metadata.cells.cell_id + 1;

end

