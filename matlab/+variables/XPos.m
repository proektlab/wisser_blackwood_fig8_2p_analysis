classdef XPos < variables.Variable
    methods
        function obj = XPos
            obj.Name = "X position";
            obj.Unit = "cm";
        end

        function [vals, frames] = get_vals(obj, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            % position in cm relative to starting location
            pos_x = s_behav.trial_pos{k_trial}(:, 1);
            vals = units2cm(pos_x);
            frames = 1:length(vals);
        end
    end
end