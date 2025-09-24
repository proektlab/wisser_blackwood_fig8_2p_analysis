function uuid = get_latest_exported_cnmf_uuid(mouse_id, session_id_or_name, opts)
% Find the UUID for given mouse/session/etc with latest-modified activity or metadata file
% This is important to use as the default for both load_activity and load_session_metadata to
% prevent mismatching UUIDs from being loaded (shouldn't typically happen, but could be edge cases)

arguments
    mouse_id (1,1) string
    session_id_or_name {mustBeA(session_id_or_name, ["string", "char", "double"])}
    opts.tag (1,1) string = ""
    opts.rec_type (1,1) string = "learning_ppc"
end

% search for files of both types
[~, ~, export_dir] = get_data_dirs(mouse_id, opts.rec_type);
all_files = dir(export_dir);

activity_table = find_matching_uuids(all_files, "activity");
metadata_table = find_matching_uuids(all_files, "metadata");

% join on uuid to find only UUIDs with both activity and metadata file
joined_table = innerjoin(activity_table, metadata_table, "Keys", "uuid");

if isempty(joined_table)
    error('No pairs of activity and metadata files with same UUID found');
end

% find maximum date among both types of files
all_dts = joined_table{:, ["activity_dt", "metadata_dt"]};
[~, best_ind] = max(max(all_dts, [], 2));
uuid = joined_table{best_ind, "uuid"};

    function uuid_table = find_matching_uuids(files, file_type)
        re = build_celldata_filename(mouse_id, session_id_or_name, file_type, tag=opts.tag);
        uuids = regexp({files.name}', re, 'tokens', 'once');
        b_match = ~cellfun('isempty', uuids);
        uuids = string(vertcat(uuids{b_match}));
        uuid_table = table(uuids, datetime({files(b_match).date}'), ...
            'VariableNames', ["uuid", file_type + "_dt"]);
    end
end