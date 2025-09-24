classdef CorrectSide < trial_subsets.TrialSubset
    methods
        function obj = CorrectSide
            obj.Name = "correct side (turn or wall)";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter = s_behav.hit_wall_correct;
        end
    end
end