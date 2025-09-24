classdef Correct < variables.Variable
    % 1 for correct choice, -1 for incorrect, and 0 for no choice,
    % repeated to the number of frames in the trial
    methods
        function obj = Correct
            obj.Name = "Correctness";
            obj.Unit = "";
        end

        function [vals, frames] = get_vals(~, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            frames = 1:length(s_behav.trial_times{k_trial});
            switch s_behav.correct(k_trial)
                case 1
                    correct_val = 1;
                case 0
                    correct_val = -1;
                otherwise  % nan
                    correct_val = 0;
            end
            vals = repmat(correct_val, 1, length(frames));
        end
    end
end