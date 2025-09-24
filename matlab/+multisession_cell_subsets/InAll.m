classdef InAll < multisession_cell_subsets.All
    % Equivalent to All(All) - intersection of all cells across all sessions.
    methods
        function obj = InAll
            obj = obj@multisession_cell_subsets.All(cell_subsets.All);
            obj.Name = "cells present in all sessions";
        end
    end
end

