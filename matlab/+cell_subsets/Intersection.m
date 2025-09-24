classdef Intersection < cell_subsets.CellSubset
    % combines multiple CellSubset objects to generate a mask of their intersection
    properties
        Supersets (1,:) cell_subsets.CellSubset
    end

    methods
        function obj = Intersection(supersets)
            arguments (Repeating)
                supersets (1,1) cell_subsets.CellSubset
            end
            obj.Supersets = horzcat(supersets{:});
            if isempty(obj.Supersets)
                obj.Name = "all ROIs";
            else
                superset_names = arrayfun(@(sset) sset.Name, obj.Supersets);
                obj.Name = "intersection of " + join(superset_names, ", ");
            end
        end

        function inds = get_inds(obj, metadata)
            arguments
                obj
                metadata (1,1) struct
            end

            inds = 1:height(metadata.cells);
            for superset = obj.Supersets
                inds = intersect(inds, superset.get_inds(metadata));
            end
        end
    end
end