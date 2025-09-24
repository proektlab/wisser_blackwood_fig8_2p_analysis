classdef YPosFromCue < variables.Variable
    properties
        Range (1,2) double
        Reversed (1,1) logical
    end

    methods
        function obj = YPosFromCue(opts)
            arguments
                opts.range (1,2) double = [-inf, inf]
                opts.reversed (1,1) logical = false
            end

            if opts.reversed
                obj.Name = "Distance back from cue";
            else
                obj.Name = "Y position relative to cue";
            end
            obj.Unit = "cm";
            obj.Range = opts.range;
            obj.Reversed = opts.reversed;
        end

        function [vals, frames] = get_vals(obj, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            % cue location is saved in a weird way (distance to visual cue)
            vis_cue_y = (s_behav.variables.tWallY + s_behav.variables.backWallY) / 2 - 7.5;
            if isempty(s_behav.cue_dist)
                error('This session does not have cues');
            else
                cue_y = vis_cue_y - s_behav.cue_dist(k_trial);
            end

            % get position during trial relative to this point
            pos_y = s_behav.trial_pos{k_trial}(:, 2);
            pos_y_from_cue = pos_y - cue_y;
            pos_y_cm = units2cm(pos_y_from_cue);

            b_use = pos_y_cm >= obj.Range(1) & pos_y_cm <= obj.Range(2);
            vals = pos_y_cm(b_use);
            if obj.Reversed
                vals = -vals;
            end
            frames = find(b_use);
        end
    end
end