classdef RightSideResponse < trial_subsets.TrialSubset
    methods
        function obj = RightSideResponse
            obj.Name = "right side response";
            obj.Supersets = trial_subsets.All;
        end

        function filter = get_particular_filter(~, s_behav)
            filter_turn = s_behav.responses == 1;
            filter_wall_corr = s_behav.correct_dirs == 1 & s_behav.hit_wall_correct;
            filter_wall_incorr = s_behav.correct_dirs == 0 & s_behav.hit_wall_incorrect;
            filter = filter_turn | filter_wall_corr | filter_wall_incorr;
        end
    end
end