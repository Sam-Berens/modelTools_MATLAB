function [condXs,linEsts] = getCondEsts(mdl,condXs,linXs,values)
% getCondEsts.m
% Compute condition estimates and 95% CIs for experimental conditions.
% Sam Berens (s.berens@sussex.ac.uk)
% 05/04/2025
%
% condXs = getCondEsts(mdl, condXs)
% [condEsts, linEsts] = getCondEsts(mdl, condXs, linXs)
% [condEsts, linEsts] = getCondEsts(mdl, condXs, linXs, values)
%
% DESCRIPTION:
%   This function calculates the predicted response and corresponding 95%
%   confidence interval for each experimental condition. It iterates over
%   each condition weight vector provided in the input table, computes the
%   predicted response using getXEUL, and then constructs a table with the
%   estimates and confidence intervals.
%
% INPUTS:
%   mdl    - A fitted model containing coefficient estimates, covariance
%            matrix, and degrees of freedom.
%   condXs - A table with row names indicating condition labels and a 
%            column ('X') containing the condition weight vectors.
%   linXs  - Optional templates from getTreatWeights. When supplied,
%            linEsts contains estimates across each linear predictor's
%            observed range (see getLinEsts).
%   values - Optional structure of explicit predictor values, with fields
%            named after the linear factors (e.g., values.Age = -2:0.1:2).
%
% OUTPUT:
%   condXs - A table containing:
%            est  - The predicted response for each condition.
%            Ci95 - A two-column matrix with the lower and upper bounds of 
%                   the 95% confidence interval.
%   linEsts - A structure of tables with continuous estimates, populated
%             when linXs is supplied (see getLinEsts for table columns).
%
% USAGE EXAMPLE:
%   condEsts = getCondEsts(mdl, condXs);
%
% NOTES:
%   - The function leverages getXEUL to handle interaction terms and apply
%     the model's inverse link function if necessary.
% 
if ~istable(condXs) || ~ismember('X',condXs.Properties.VariableNames)
    error('modelTools:InvalidConditionTable','Supply a table with an X variable.');
end
condName = condXs.Properties.RowNames;
if isempty(condXs.X)
    est = zeros(0,1);
    Ci95 = zeros(0,2);
else
    inputs = num2cell(condXs.X,1);
    [~,est,low,upp] = getXEUL(mdl,inputs{:});
    Ci95 = [low,upp];
end
condXs = table(est,Ci95);
condXs.Properties.RowNames = condName;
linEsts = struct();
if nargin >= 3
    if nargin < 4
        values = struct();
    end
    linEsts = getLinEsts(mdl,linXs,values);
end
return
