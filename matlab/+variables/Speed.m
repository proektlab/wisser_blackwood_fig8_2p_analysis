classdef Speed < variables.Variable
    properties
        Max (1,1) double = inf
    end

    methods
        function obj = Speed(opts)
            arguments
                opts.max (1,1) double = inf
            end

            obj.Name = "Running speed";
            obj.Unit = "cm/s";
            obj.Max = opts.max;
        end

        function [vals, frames] = get_vals(obj, s_behav, k_trial, ~)
            arguments (Output)
                vals (:, 1) double
                frames (:, 1) double
            end

            pos = s_behav.trial_pos{k_trial};
            pos_cm = units2cm(pos);
            dpos = diff(pos_cm, [], 1);
            dists = vecnorm(dpos, 2, 2);
            dt = diff(s_behav.trial_times{k_trial});
            vals = dists ./ dt(:);
            frames = 1.5:length(pos)-0.5;

            % filter out velocities that fall outside valid range
            is_valid = vals <= obj.Max;
            vals = vals(is_valid);
            frames = frames(is_valid);
        end
    end
end
