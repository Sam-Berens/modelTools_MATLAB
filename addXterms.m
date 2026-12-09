function [X] = addXterms(X,xTermStruct)
% addXterms.m
% Augment a design matrix with interaction terms.
% Sam Berens (s.berens@sussex.ac.uk)
% 05/04/2025
% 
% X = addXterms(X, xTermStruct) calculates interaction terms for the design
% matrix X based on the provided structure that defines which main effects
% are combined.
% 
% INPUTS:
%   X           - A design matrix with columns corresponding to main 
%                 effects, in coefficient order, or a full matrix of model
%                 weights. Full matrices are preserved unchanged.
%   xTermStruct - A cell array where each element specifies the indices of 
%                 main effects that contribute to a term. For a main
%                 effect, the element is simply its own column index; for 
%                 interactions, it is an array of indices.
% 
% OUTPUT:
%   X - The updated design matrix that includes both the original main 
%       effect columns and additional columns for the interaction terms, 
%       computed as the product of the corresponding main effect values.
% 
% USAGE EXAMPLE:
%   X = addXterms(X, xTermStruct);
% 
j = size(X,2);
k = numel(xTermStruct);
simpleIdx = find(cellfun(@numel,xTermStruct)==1);
if j == k
    % A full matrix can contain deliberate weights that are not products
    % of its main-effect columns (e.g., marginal predictions).
    return
elseif j == numel(simpleIdx)
    simpleX = X;
    X = zeros(size(X,1),k);
    X(:,simpleIdx) = simpleX;
    toAdd = find(cellfun(@numel,xTermStruct)>1);
elseif j < k && all(simpleIdx <= j)
    % Also permit an existing prefix containing all the main effects.
    X = [X,zeros(size(X,1),k-j)];
    toAdd = (j+1):k;
else
    error('modelTools:InvalidDesignSize',...
        'Supply all main-effect columns or a full set of model weights.');
end
for iK = reshape(toAdd,1,[])
    sX = X(:,xTermStruct{iK});
    X(:,iK) = prod(sX,2);
end
return
