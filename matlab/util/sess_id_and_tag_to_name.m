function sess_name = sess_id_and_tag_to_name(sess_id_or_name, tag)

arguments
    sess_id_or_name {mustBeA(sess_id_or_name, ["string", "char", "double"])}
    tag (1,1) string = ""
end

if ~isscalar(sess_id_or_name) && ~ischar(sess_id_or_name)
    error('Session ID/name must be scalar');
end


if ~isstring(sess_id_or_name)
    sess_id_or_name = string(sess_id_or_name);
end

if strlength(tag) > 0
    sess_name = sess_id_or_name + "_" + tag;
else
    sess_name = sess_id_or_name;
end


end