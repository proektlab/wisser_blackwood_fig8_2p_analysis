function fractional_scans = get_fractional_scans_for_rois(com_y, plane, scan_file, n_scans)
% Use centers of mass (y/plane) to infer
% the fractional scan numbers at which each ROI was measured.

arguments
    com_y (:, 1) double
    plane (:, 1) double
    scan_file {mustBeFile}
    n_scans (1,1) double
end

load(scan_file, 'info');
n_planes = size(info.etl_table, 1);

scan_start_offsets = plane + com_y/info.sz(1);

% get fractional scan corresponding to each sample at each ROI
fractional_scans = (0:n_planes:n_scans*n_planes-1) + scan_start_offsets;

end