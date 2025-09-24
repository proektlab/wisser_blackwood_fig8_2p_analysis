classdef AutoAccepted < cell_subsets.CellSubset
    methods
        function obj = AutoAccepted()
            obj.Name = "automatically accepted cells";
        end

        function inds = get_inds(~, metadata)
            arguments
                ~
                metadata (1,1) struct
            end
            inds = metadata.cells.cell_id(metadata.cells.auto_accepted);
        end
    end
end