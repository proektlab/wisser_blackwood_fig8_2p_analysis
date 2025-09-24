function filename = build_celldata_filename(mouse_id, session_id_or_name, type, opts)
% Make activity or metadata filename. If uuid is unspecified, returns a regex to find
% files with any or no uuid.

arguments
    mouse_id (1,1) string
    session_id_or_name {mustBeA(session_id_or_name, ["string", "char", "double"])}
    type (1,1) string {mustBeMember(type, ["activity", "metadata"])}
    opts.tag (1,1) string = ""
    opts.uuid (1,1) string = ""
end

[sess_id, tag] = parse_session_name(session_id_or_name);
if strlength(opts.tag) > 0
    if strlength(tag) > 0
        warning('Both tag and session name including tag were passed; using explicitly-passed tag');
    end
    tag = opts.tag;
end

if strlength(tag) > 0
    tagstr = "_" + tag;
else
    tagstr = "";
end

if strlength(opts.uuid) == 0
    uuidstr = "([0-9a-f-]+)";
else
    uuidstr = opts.uuid;
end

re_base = sprintf("%s_%03d%s_%s", mouse_id, sess_id, tagstr, uuidstr);
switch type
    case "activity"
        filename = re_base + "_activity.mat";
    case "metadata"
        filename = re_base + "_metadata.pkl";
end

end