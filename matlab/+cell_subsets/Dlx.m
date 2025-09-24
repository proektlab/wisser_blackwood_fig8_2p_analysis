classdef Dlx < cell_subsets.CellSubset
    methods
        function obj = Dlx()
            obj.Name = "Dlx-positive cells";
        end

        function inds = get_inds(~, metadata)
            arguments
                ~
                metadata (1,1) struct
            end
            
            accepted = metadata.cells.accepted;
            dlx = metadata.cells.matched_to_structural;
            if any(isnan(dlx))
                error('Match to structural not available for this session');
            end

            inds = metadata.cells.cell_id(accepted & dlx);
        end
    end
end