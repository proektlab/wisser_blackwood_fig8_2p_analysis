classdef Intersection < multisession_cell_subsets.MultisessionCellSubset
    % Intersection of multiple MultisessionCellSubsets
    properties
        Supersets (1,:) multisession_cell_subsets.MultisessionCellSubset
    end
    
    methods
        function obj = Intersection(supersets)
            arguments (Repeating)
                supersets (1,1) multisession_cell_subsets.MultisessionCellSubset
            end
            obj.Supersets = horzcat(supersets{:});
            if isempty(obj.Supersets)
                obj.Name = "all ROIs";
            else
                superset_names = arrayfun(@(sset) sset.Name, obj.Supersets);
                obj.Name = "intersection of " + join(superset_names, ", ");
            end
        end
        
        function union_inds = get_union_inds(obj, multisession_data, session_names)
            arguments
                obj
                multisession_data (1,1) struct
                session_names (:,1) string
            end
            
            union_inds = 1:size(multisession_data.assignments, 1);
            for superset = obj.Supersets
                superset_inds = superset.get_union_inds(multisession_data, session_names);
                union_inds = intersect(union_inds, superset_inds);
            end
        end
    end
end

