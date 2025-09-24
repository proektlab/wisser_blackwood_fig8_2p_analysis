classdef Fraction < multisession_cell_subsets.FromSingleSessionSubsets
    % Applies a CellSubset to each session and selects cells that are present and
    % satisfy criteria in at least a certain fraction of them.
    properties
        Frac (1,1) double
    end

    methods
        function obj = Fraction(cell_subset, fraction)
            arguments
                cell_subset (1,1) cell_subsets.CellSubset
                fraction (1,1) double
            end
            obj.CellSubset = cell_subset;
            obj.Frac = fraction;
            obj.Name = cell_subset.Name + sprintf(" in >= %.3g%% of sessions", fraction * 100);
        end
    end

    methods (Access=protected)
        function union_mask = combine_session_union_masks(obj, session_union_masks)
            arguments
                obj
                session_union_masks (:,:) logical
            end

            union_mask = mean(session_union_masks, 2) >= obj.Frac;
        end
    end
end

