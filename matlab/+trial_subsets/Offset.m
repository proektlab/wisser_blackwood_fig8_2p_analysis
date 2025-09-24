classdef Offset < trial_subsets.TrialSubset
    % trials that are a certain number before or after a given set of trials
    properties
        BaseSubset (1,1) trial_subsets.TrialSubset = trial_subsets.All  % must have a default even though it's never used
        OffsetValue (1,1) double {mustBeInteger}
    end
    
    methods
        function obj = Offset(offset_val, opts)
            arguments
                offset_val (1,1) double {mustBeInteger}
                opts.from (1,1) trial_subsets.TrialSubset
            end

            obj.BaseSubset = opts.from;
            obj.OffsetValue = offset_val;
            if offset_val == 0
                obj.Name = obj.BaseSubset.Name;
            elseif offset_val < 0
                obj.Name = sprintf('%d before %s', -offset_val, obj.BaseSubset.Name);
            else
                obj.Name = sprintf('%d after %s', offset_val, obj.BaseSubset.Name);
            end
        end

        function filter = get_particular_filter(obj, s_behav)
            sub_filter = obj.BaseSubset.get_mask(s_behav);
            sub_inds = find(sub_filter);
            inds = sub_inds + obj.OffsetValue;
            inds(inds < 1) = [];
            inds(inds > length(sub_filter)) = [];
            filter = false(size(sub_filter));
            filter(inds) = true;
        end
    end
end