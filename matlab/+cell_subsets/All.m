classdef All < cell_subsets.CellSubset
    methods
        function obj = All()
            obj.Name = "all ROIs";
        end

        function inds = get_inds(~, metadata)
            arguments
                ~
                metadata (1,1) struct
            end
            inds = metadata.cells.cell_id;
        end
    end
end