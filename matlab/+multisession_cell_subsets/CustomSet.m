classdef CustomSet < multisession_cell_subsets.MultisessionCellSubset
    % Set of cells defined by an explicit list or boolean mask
    % This is also the default class for converting non-MultisessionCellSubset objects.
    properties
        CustomUnionInds (:,1) double {mustBeInteger}
    end

    methods
        function obj = CustomSet(union_inds, name)
            arguments
                union_inds
                name string = "custom set of cells"
            end
            obj.Name = name;
            if islogical(union_inds)
                obj.CustomUnionInds = reshape(find(union_inds), [], 1);
            else
                obj.CustomUnionInds = reshape(union_inds, [], 1);
            end
        end

        function union_inds = get_union_inds(obj, ~, ~)
            union_inds = obj.CustomUnionInds;
        end
    end
end