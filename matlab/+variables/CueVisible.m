classdef CueVisible < variables.Variable
    methods
        function obj = CueVisible
            obj.Name = "Cue visible";
            obj.Unit = "";
        end

        function [vals, frames] = get_vals(~, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            frames = 1:length(s_behav.trial_times{k_trial});
            if isempty(s_behav.cue_dist)
                % visual session
                vals = false(1, length(frames));
            else
                % cue location is saved in a weird way (distance to visual cue)
                vis_cue_y = (s_behav.variables.tWallY + s_behav.variables.backWallY) / 2 - 7.5;
                cue_y = vis_cue_y - s_behav.cue_dist(k_trial);
                pos_y = s_behav.trial_pos{k_trial}(:, 2);
                vals = pos_y <= cue_y;
            end
        end
    end
end
