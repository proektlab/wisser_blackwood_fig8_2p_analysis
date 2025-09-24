classdef Union < cell_subsets.CellSubset
    % combines multiple CellSubset objects to generate a mask of their union
    properties
        Subsets (1,:) cell_subsets.CellSubset
    end

    methods
        function obj = Union(subsets)
            arguments (Repeating)
                subsets (1,1) cell_subsets.CellSubset
            end
            obj.Subsets = horzcat(subsets{:});
            if isempty(obj.Subsets)
                obj.Name = "no ROIs";
            else
                subset_names = arrayfun(@(sset) sset.Name, obj.Subsets);
                obj.Name = "union of " + join(subset_names, ", ");
            end
        end

        function inds = get_inds(obj, metadata)
            arguments
                obj
                metadata (1,1) struct
            end

            inds = double.empty(1, 0);
            for subset = obj.Subsets
                inds = union(inds, subset.get_inds(metadata));
            end
        end
    end
end