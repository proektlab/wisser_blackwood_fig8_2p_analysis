classdef Heading < variables.Variable
    methods
        function obj = Heading
            obj.Name = "Heading";
            obj.Unit = "radians";
        end

        function [vals, frames] = get_vals(~, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            % NOTE:
            %  - a heading of 0 equals 90deg to the right
            %  - a heading of pi/2 equals forward
            vals = s_behav.trial_angles{k_trial};
            % unwrap to avoid values > 2pi or < 0
            vals = mod(vals, 2*pi);
            frames = 1:length(vals);
        end
    end
end