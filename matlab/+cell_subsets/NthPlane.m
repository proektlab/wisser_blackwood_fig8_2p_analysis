classdef NthPlane < cell_subsets.CellSubset
    properties
        PlaneNum (1,1) double {mustBeInteger, mustBePositive} = 1
    end

    methods
        function obj = NthPlane(n)
            arguments
                n (1,1) double {mustBeInteger, mustBePositive}
            end
            obj.PlaneNum = n;
            obj.Name = sprintf("ROIs in plane %d", n);
        end

        function inds = get_inds(obj, metadata)
            arguments
                obj
                metadata (1,1) struct
            end

            inds = metadata.cells.cell_id(round(metadata.cells.com_z) == obj.PlaneNum - 1); % 1- to 0-based
        end
    end
end