classdef Union < multisession_cell_subsets.MultisessionCellSubset
    % Union of multiple MultisessionCellSubsets
    properties
        Subsets (1,:) multisession_cell_subsets.MultisessionCellSubset
    end
    
    methods
        function obj = Union(subsets)
            arguments (Repeating)
                subsets (1,1) multisession_cell_subsets.MultisessionCellSubset
            end
            obj.Subsets = horzcat(subsets{:});
            if isempty(obj.Subsets)
                obj.Name = "no ROIs";
            else
                subset_names = arrayfun(@(sset) sset.Name, obj.Subsets);
                obj.Name = "union of " + join(subset_names, ", ");
            end
        end
        
        function union_inds = get_union_inds(obj, multisession_data, session_names)
            arguments
                obj
                multisession_data (1,1) struct
                session_names (:,1) string
            end
            
            union_inds = double.empty(1, 0);
            for subset = obj.Subsets
                subset_inds = subset.get_union_inds(multisession_data, session_names);
                union_inds = union(union_inds, subset_inds);
            end
        end
    end
end

