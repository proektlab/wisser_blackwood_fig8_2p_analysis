classdef (Abstract) TrialSubset < matlab.mixin.Heterogeneous
    % Defines a category of T-maze trials to analyze based on one or more criteria
    % that can be evaluated from the VR result struct. Examples:
    %  - all trials
    %  - correct trials
    %  - left turn trials
    %  - completed trials (non-timeout, non-wall)
    % etc.
    % Calling the method get_mask(s_behav) returns a logical mask that is true for trials to use.
    % The "Supersets" property may be used by subclasses; if nonempty, it should be an array of
    % other TrialSubsets. The mask returned by get_mask will then be a subset of all of these
    % supersets (though not necessarily the full intersection).

   properties
       Name string
       Supersets (1,:) trial_subsets.TrialSubset = trial_subsets.TrialSubset.empty(1, 0)
   end

   methods (Static, Sealed, Access=protected)
       function cobj = convertObject(~, custom_inds)
           % allows a boolean mask or int vector to be implicitly converted to a CustomSet
           % when it is used as the type in argument validation
           cobj = trial_subsets.CustomSet(custom_inds);
       end
   end

   methods (Sealed)
       function obj = and(obj1, obj2)
           % Implement &; return TrialSubset that is an intersection of the given subsets.
           arguments
               obj1 trial_subsets.TrialSubset
               obj2 trial_subsets.TrialSubset
           end

           if ~isscalar(obj1) || ~isscalar(obj2)
               obj = generic_bsxfun(@and, obj1, obj2);             
           else
               if isa(obj1, 'handle')
                   % I just put this check here in case I decide to make this a handle class in the future
                   error('Must make TrialSubset copyable and use copy to get expected behavior');
               end
               obj = obj1;
               obj.Supersets(1, end+1) = obj2;
               obj.Name = sprintf('%s AND %s', obj1.Name, obj2.Name);
           end
       end

       function obj = or(obj1, obj2)
           % Implement |; return TrialSubset that is a union of the given subsets
           arguments
               obj1 trial_subsets.TrialSubset
               obj2 trial_subsets.TrialSubset
           end

           if ~isscalar(obj1) || ~isscalar(obj2)
               obj = generic_bsxfun(@or, obj1, obj2);
           else
               obj = trial_subsets.Union(obj1, obj2);
           end
       end

       function obj = plus(obj, offset)
           % implement subset + k to get an offset of k trials from a given TrialSubset
           arguments
               obj trial_subsets.TrialSubset
               offset double {mustBeInteger}
           end

           if ~isscalar(obj) || ~isscalar(offset)
               obj = generic_bsxfun(@plus, obj, offset);
           elseif offset ~= 0
               obj = trial_subsets.Offset(offset, from=obj);
           end
       end

       function obj = minus(obj, offset)
           obj = plus(obj, -offset);
       end
   end

   methods
       function mask = get_mask(obj, s_behav)
           mask = true(length(s_behav.trial_times), 1);

           % apply superset filters
           for superset = obj.Supersets
               mask = mask & superset.get_mask(s_behav);
           end

           % apply particular filtering
           mask = mask & obj.get_particular_filter(s_behav);
       end
   end

   methods (Abstract)
       filter = get_particular_filter(obj, s_behav)
       % Override to implement the filter for a particular subset
       % Inputs are the object and a scalar struct of behavioral data
       % Output should be a (:,1) boolean mask
   end
end