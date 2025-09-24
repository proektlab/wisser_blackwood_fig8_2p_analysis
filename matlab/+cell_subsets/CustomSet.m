classdef CustomSet < cell_subsets.CellSubset
    % Set of cells defined by an explicit list or boolean mask
    % This is also the default class for converting non-CellSubset objects.
    properties
        CustomInds (:,1) double {mustBeInteger}
    end

    methods
        function obj = CustomSet(inds, name)
            arguments
                inds
                name string = "custom set of cells"
            end
            obj.Name = name;
            if islogical(inds)
                obj.CustomInds = reshape(find(inds), [], 1);
            else
                obj.CustomInds = reshape(inds, [], 1);
            end
        end

        function inds = get_inds(obj, ~)
            inds = obj.CustomInds;
        end
    end
end