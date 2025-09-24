function root_dir = root_data_dir(set_value)
% sets or gets root data directory

arguments
    set_value (1,:) char = ''
end

persistent saved_root_dir

if ~isempty(set_value)
    saved_root_dir = set_value;
elseif isempty(saved_root_dir)
    error('Root data directory is not set');
end

root_dir = saved_root_dir;

end