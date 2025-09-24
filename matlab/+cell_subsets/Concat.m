classdef Concat < cell_subsets.CellSubset
    % Concatenation of multiple sets. Unlike Union, this does not change the order of
    % each part or eliminate duplicates (so it's potentially a multiset)
    
    properties
        Parts (1,:) cell_subsets.CellSubset
    end
    
    methods
        function obj = Concat(parts)
            arguments (Repeating)
                parts (1,1) cell_subsets.CellSubset
            end
            obj.Parts = horzcat(parts{:});
            if isempty(obj.Parts)
                obj.Name = "no ROIs";
            else
                part_names = arrayfun(@(p) p.Name, obj.Parts);
                obj.Name = "concatenation of " + join(part_names, ", ");
            end
        end
        
        function inds = get_inds(obj, metadata)
            arguments
                obj
                metadata (1,1) struct
            end

            part_inds = arrayfun(@(p) reshape(p.get_inds(metadata), [], 1), obj.Parts, 'uni', false);
            inds = vertcat(part_inds{:});
        end
    end
end

