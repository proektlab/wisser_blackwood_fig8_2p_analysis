function [sess_id, tag] = parse_session_name(session_id_or_name)
% break apart session name into numeric sess_id and tag

arguments (Input)
    session_id_or_name {mustBeA(session_id_or_name, ["string", "char", "double"])}
end

arguments (Output)
    sess_id (1,1) double {mustBeInteger}
    tag (1,1) string
end

if isnumeric(session_id_or_name)
    sess_id = session_id_or_name;
    tag = "";
    return;
end

session_name = char(session_id_or_name);
underscore_ind = find(session_name == '_', 1);
if isempty(underscore_ind)
    sess_id = str2double(session_name);
    tag = "";
else
    sess_id = str2double(session_name(1:underscore_ind-1));
    tag = string(session_name(underscore_ind+1:end));
end

if isnan(sess_id)
    error('Invalid session name %s', session_name);
end

end