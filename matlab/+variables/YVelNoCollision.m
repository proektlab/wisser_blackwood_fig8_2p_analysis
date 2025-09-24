classdef YVelNoCollision < variables.Variable
    properties
        ValidRange (1,2) double = [-inf, inf]
    end

    methods
        function obj = YVelNoCollision(opts)
            arguments
                opts.valid_range (1,2) double = [-inf, inf]
            end

            obj.Name = "Forward velocity (ignoring collisions)";
            obj.Unit = "cm/s";
            obj.ValidRange = opts.valid_range;
        end

        function [vals, frames] = get_vals(obj, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            pos_y = s_behav.trial_pos_no_collision{k_trial}(:, 2);
            pos_y_cm = units2cm(pos_y);
            dy = diff(pos_y_cm);
            dt = diff(s_behav.trial_times{k_trial});
            vals = dy(:) ./ dt(:);
            frames = 1.5:length(pos_y)-0.5;

            % filter out velocities that fall outside valid range
            is_valid = vals >= obj.ValidRange(1) & vals <= obj.ValidRange(2);
            vals = vals(is_valid);
            frames = frames(is_valid);
        end
    end
end
