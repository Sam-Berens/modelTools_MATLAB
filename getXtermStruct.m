function [xTermStruct] = getXtermStruct(coefName)
% getXtermStruct.m
% Parse coefficient names to determine interaction structure.
% Sam Berens (s.berens@sussex.ac.uk)
% 05/04/2025
% 
% xTermStruct = getXtermStruct(coefName) processes a cell array of
% coefficient names to identify which coefficients correspond to main
% effects and which represent interactions.
% 
% INPUT:
%   coefName - A cell array of strings representing the names of 
%              coefficients. Interaction terms are indicated by
%              colon-separated names.
% 
% OUTPUT:
%   xTermStruct - A cell array where each element corresponds to a
%                 coefficient. For a main effect, the element is its own
%                 index. For an interaction term, it contains the indices
%                 of the main effects that form the interaction.
% 
% USAGE EXAMPLE:
%   coefName = {'(Intercept)', 'A', 'B', 'A:B'};
%   xTermStruct = getXtermStruct(coefName);
% 
coefName = cellstr(coefName);
if numel(unique(coefName)) ~= numel(coefName)
    error('modelTools:DuplicateCoefficientNames',...
        'Coefficient names must be unique.');
end
isXterm = contains(coefName,':');
simpleIdx = find(~isXterm);
xTermStruct = cell(size(isXterm));
for iInter = 1:1:numel(xTermStruct)
    if isXterm(iInter)
        [found,idx] = ...
            ismember(split(coefName{iInter},':'),coefName(~isXterm));
        if ~all(found)
            error('modelTools:MissingMainEffect',...
                'Every component of interaction "%s" must have a main effect.',...
                coefName{iInter});
        end
        xTermStruct{iInter} = reshape(simpleIdx(idx),[],1);
    else
        xTermStruct{iInter} = iInter;
    end
end
return
