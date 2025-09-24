classdef CustomSet < trial_subsets.TrialSubset
    % Set of trials defined by an explicit list or boolean mask (over all VR trials).
    % This is also the default class for converting non-TrialSubset objects.

    properties
        CustomInds (:,1) double {mustBeInteger}
    end

    methods
        function obj = CustomSet(inds, name)
            arguments
                inds
                name string = "custom set of"
            end
            obj.Name = name;
            if islogical(inds)
                obj.CustomInds = reshape(find(inds), [], 1);
            else
                obj.CustomInds = reshape(inds, [], 1);
            end
        end

        function filter = get_particular_filter(obj, s_behav)
            arguments
                obj
                s_behav (1,1) struct
            end
            filter = false(length(s_behav.trial_times), 1);
            filter(obj.CustomInds) = true;
        end
    end
end