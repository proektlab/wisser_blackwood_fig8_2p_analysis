classdef CueDirection < variables.Variable
    % Left or right cue just repeated to the number of frames in the trial
    properties
        LeftValue double = -1
    end

    methods
        function obj = CueDirection(opts)
            arguments
                opts.left_value double = -1  % which value to assign to left cues (right cues are 1)
            end
            obj.LeftValue = opts.left_value;
            obj.Name = "Cue direction";
            obj.Unit = "";
        end

        function [vals, frames] = get_vals(obj, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            frames = 1:length(s_behav.trial_times{k_trial});
            if s_behav.correct_dirs(k_trial) == 1
                cue_val = 1;
            else
                cue_val = obj.LeftValue;
            end

            vals = repmat(cue_val, 1, length(frames));
        end
    end
end