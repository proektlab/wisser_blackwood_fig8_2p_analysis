classdef Subset < cell_subsets.CellSubset
    % combines a CellSubset with a mask to select only some of the cells from that superset.
    % The mask can use either numerical or logical indexing.
    properties
        Mask = []
        Superset (1,1) cell_subsets.CellSubset = cell_subsets.All
    end

    methods
        function obj = Subset(mask, opts)
            arguments
                mask
                opts.of (1,1) cell_subsets.CellSubset
            end
            obj.Mask = mask;
            obj.Superset = opts.of;
            obj.Name = 'Custom subset of ' + obj.Superset.Name;
        end

        function inds = get_inds(obj, metadata)
            arguments
                obj
                metadata (1,1) struct
            end

            superset_inds = obj.Superset.get_inds(metadata);
            inds = superset_inds(obj.Mask);
        end
    end
end