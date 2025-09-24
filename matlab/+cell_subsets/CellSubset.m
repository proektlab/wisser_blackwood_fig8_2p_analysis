classdef (Abstract) CellSubset < handle & matlab.mixin.Heterogeneous
    % Defines a set of cells to include, based on information in saved cell data. Examples:
    %  - all accepted cells
    %  - accepted cells that are marked as inhibitory (Dlx+)
    %  - accepted cells that are unmarked and thus possibly excitatory (Dlx-)
    %  - cells with a receptive field for a certain variable
    % The method get_inds(metadata) should return a vector of 1-based indices.

    properties
        Name string
    end

    methods (Static, Sealed, Access=protected)
        function cobj = convertObject(~, custom_inds)
            % allows a boolean mask or int vector to be implicitly converted to a CustomSet
            % when it is used as the type in argument validation
            cobj = cell_subsets.CustomSet(custom_inds);
        end

        function default_obj = getDefaultScalarElement
            default_obj = cell_subsets.CustomSet([]);
        end
    end

    methods (Sealed)
        function obj = and(obj1, obj2)
            % Implement &; return CellSubset that is an intersection of the given subsets
            arguments
                obj1 (1,1) cell_subsets.CellSubset
                obj2 (1,1) cell_subsets.CellSubset
            end
            obj = cell_subsets.Intersection(obj1, obj2);
        end

        function obj = or(obj1, obj2)
            % Implement |; return CellSubset that is a union of the given subsets
            arguments
                obj1 (1,1) cell_subsets.CellSubset
                obj2 (1,1) cell_subsets.CellSubset
            end
            obj = cell_subsets.Union(obj1, obj2);
        end
    end

    methods (Abstract)
        inds = get_inds(obj, metadata)
        % metadata: struct containing the cell (meta)data for this session.
    end
end