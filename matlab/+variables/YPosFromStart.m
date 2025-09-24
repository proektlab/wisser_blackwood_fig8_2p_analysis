classdef YPosFromStart < variables.Variable
    properties
        MaxDist double {mustBeScalarOrEmpty}
    end

    methods
        function obj = YPosFromStart(opts)
            arguments
                opts.max_dist double {mustBeScalarOrEmpty} = []
            end
            obj.Name = "Distance forward from start";
            obj.Unit = "cm";
            obj.MaxDist = opts.max_dist;
        end

        function [vals, frames] = get_vals(obj, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            % position in cm relative to starting location
            pos_y = s_behav.trial_pos{k_trial}(:, 2);
            pos_y_from_start = pos_y - s_behav.start_y(k_trial);
            pos_y_cm = units2cm(pos_y_from_start);

            if ~isempty(obj.MaxDist)
                b_use = pos_y_cm <= obj.MaxDist;
                vals = pos_y_cm(b_use);
                frames = find(b_use);
            else
                vals = pos_y_cm;
                frames = 1:length(pos_y_cm);
            end
        end
    end
end