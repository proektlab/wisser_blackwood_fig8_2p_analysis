function dist_cm = units2cm(dist_units, forward_scaling)
% converts ViRMEn units to centimeters, based on empirical calibration

% ----- to update when changing velocityScaling: --------
if ~exist('forward_scaling', 'var') || isempty(forward_scaling)
    forward_scaling = 188;
end
% -------------------------------------------------------

% ----- to update based on calibration: ------
units_per_rotation_cal = 149;
calibration_scaling = 250;
% --------------------------------------------

units_per_rotation = units_per_rotation_cal * forward_scaling / calibration_scaling;
ball_circ_in = 8 * pi;
inches_per_unit = ball_circ_in / units_per_rotation;
cm_per_unit = inches_per_unit * 2.54;
dist_cm = dist_units * cm_per_unit;

end

