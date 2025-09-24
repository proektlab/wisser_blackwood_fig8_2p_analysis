classdef Accepted < cell_subsets.CellSubset
    methods
        function obj = Accepted()
            obj.Name = "accepted cells";
        end

        function inds = get_inds(~, metadata)
            arguments
                ~
                metadata (1,1) struct
            end
            inds = metadata.cells.cell_id(metadata.cells.accepted);
        end
    end
end