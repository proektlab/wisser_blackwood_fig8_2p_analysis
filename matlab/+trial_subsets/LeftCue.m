classdef LeftCue < trial_subsets.TrialSubset
    methods
        function obj = LeftCue(opts)
            arguments
                opts.valid_only (1,1) logical = false
            end

            if opts.valid_only
                obj.Name =  "left cue & valid response";
                obj.Supersets = trial_subsets.Valid;
            else
                obj.Name = "left cue";
                obj.Supersets = trial_subsets.All;
            end
        end

        function filter = get_particular_filter(~, s_behav)
            filter = s_behav.correct_dirs == 0;
        end
    end
end