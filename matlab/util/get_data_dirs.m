function [vr_data_dir, scans_dir, cell_data_dir] = get_data_dirs(mouse_id, rec_type)
% Get directories containing 2P project data for a particular mouse

arguments
    mouse_id (1,1) string
    rec_type (1,1) string = "learning_ppc"
end

data_path = root_data_dir;
vr_data_dir = fullfile(data_path, 'vr', mouse_id, 'processed');
cell_data_dir = fullfile(data_path, 'processed', rec_type, mouse_id, 'export');
scans_dir = fullfile(data_path, 'raw', rec_type, mouse_id);

% check they all exist
for check_dir = {vr_data_dir, cell_data_dir, scans_dir}
    if ~exist(check_dir{1}, "dir")
        error('Directory %s not found - you may have to change the root directory using root_data_dir', ...
            check_dir{1});
    end
end

end

