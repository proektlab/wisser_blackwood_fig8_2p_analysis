classdef All < multisession_cell_subsets.FromSingleSessionSubsets
    % Applies a CellSubset to each session and selects cells that are present and
    % satisfy criteria in all of them.    
    methods
        function obj = All(cell_subset)
            arguments
                cell_subset (1,1) cell_subsets.CellSubset
            end
            obj.CellSubset = cell_subset;
            obj.Name = cell_subset.Name + " in all sessions";
        end
    end

    methods (Access=protected)
        function union_mask = combine_session_union_masks(~, session_union_masks)
            arguments
                ~
                session_union_masks (:,:) logical
            end

            union_mask = all(session_union_masks, 2);
        end
    end
end

