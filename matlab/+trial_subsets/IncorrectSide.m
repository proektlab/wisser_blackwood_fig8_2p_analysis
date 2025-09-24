classdef IncorrectSide < trial_subsets.TrialSubset
    methods
        function obj = IncorrectSide
            obj.Name = "incorrect side (turn or wall)";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter = s_behav.hit_wall_incorrect;
        end
    end
end