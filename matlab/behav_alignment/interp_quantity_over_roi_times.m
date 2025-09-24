function [interp_vals, scan_mask] = interp_quantity_over_roi_times(quantity, com_y, plane, scan2frame, ...
    scan_file, n_scans, opts)
% take a quantity with values over a set of VR frames and interpolate it to get the
% approximate value for each scan of each given ROI, using the center of mass of the ROI
% to interpolate between frames. scan2frame should be a linearInterpolant or other function that
% converts scan indices (0-based, with each plane treated as a separate scan) into VR frames.
%
% min_frame and max_frame allow filtering out scans based on the corresponding frame numbers
%   (by default, correspond to the minimum and maximum values in quantity_frames; otherwise,
%    any given values are clipped to these bounds.)
% quantity_frames: the frames that "quantity" are taken from (defaults to 1:length(quantity))
%
% Outputs:
%  - interp_vals: an n_rois x sum(scan_mask) matrix of interpolated values.
%       If use_average_scan_time=true, result is 1 x sum(scan_mask) based on the average time each
%       neuron was recorded rather than calculating for each neuron individually.
%  - scan_mask: an n_scans-length logical vector of which scans were included

arguments
    quantity double {mustBeVector}
    com_y (:, 1) double
    plane (:, 1) double
    scan2frame griddedInterpolant
    scan_file {mustBeFile}
    n_scans (1,1) double
    opts.min_frame (1,1) double = 1
    opts.max_frame (1,1) double = length(quantity)
    opts.quantity_frames double {mustBeVector} = 1:length(quantity)
    opts.use_average_scan_time (1,1) logical = false
end

fractional_scans = get_fractional_scans_for_rois(com_y, plane, scan_file, n_scans);
if opts.use_average_scan_time
    fractional_scans = mean(fractional_scans, 1);
end

% convert to fractional VR frames
frames = scan2frame(fractional_scans);

% filter out frames that are outside the good range
opts.min_frame = max(opts.min_frame, min([opts.quantity_frames(:); inf]));
opts.max_frame = min(opts.max_frame, max([opts.quantity_frames(:); -inf]));
scan_mask = true(n_scans, 1);
scan_mask(any(frames < opts.min_frame, 1)) = false;
scan_mask(any(frames > opts.max_frame, 1)) = false;

% finally interpolate quantity onto these frames
if isempty(frames) || ~any(scan_mask)
    % no values to interpolate, just make sure output is the right shape
    interp_vals = frames(:, scan_mask);
else
    interp_vals = interp1(opts.quantity_frames, quantity, frames(:, scan_mask));
end
end