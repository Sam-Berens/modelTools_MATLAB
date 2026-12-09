function [pValue,fStat,df1,df2,rowSign] = runFCon(H,glme)
% runFCon.m
% Compute F contrast test statistics for a given contrast matrix.
% Sam Berens (s.berens@sussex.ac.uk)
% 05/04/2025
%
% [pValue, fStat, df1, df2, rowSign] = runFCon(H, glme)
%
% DESCRIPTION:
%   This function performs an F-test for a specified contrast matrix by
%   calculating the F statistic, the degrees of freedom for the contrast
%   (df1) and the model error (df2), and the associated p-value.
%   Additionally, it returns the sign of the contrast effect (i.e., the
%   sign of H*b) to indicate the direction of the effect.
%
% INPUTS:
%   H    - A contrast matrix specifying a linear combination of model 
%          coefficients.
%   glme - A fitted generalized linear model (or similar) with fields:
%          Coefficients, CoefficientCovariance, and DFE (degrees of freedom
%          for error).
%
% OUTPUTS:
%   pValue  - The p-value corresponding to the F-test.
%   fStat   - The computed F statistic.
%   df1     - The degrees of freedom associated with the contrast (i.e., 
%             the rank of H).
%   df2     - The degrees of freedom for the model error.
%   rowSign - The sign of the contrast effect, computed as sign(H*b).
%
% USAGE EXAMPLE:
%   [p, f, df1, df2, sign] = runFCon(H, glme);
%
% NOTES:
%   - Ensure that the contrast matrix H is properly specified and that glme
%     contains all necessary fields.
% 
b = glme.Coefficients.Estimate;
C = glme.CoefficientCovariance;
validateattributes(H,{'numeric'},{'2d','real','finite','nonempty'},mfilename,'H');
if size(H,2) ~= numel(b)
    error('modelTools:InvalidContrastSize',...
        'Each contrast must have one column per model coefficient.');
end
% Work in an orthonormal basis for the row space of H. Redundant rows
% describe the same hypothesis and must not make its covariance singular.
[~,S,V] = svd(H,'econ');
s = diag(S);
df1 = sum(s > max(size(H))*eps(max(s)));
if df1 == 0
    error('modelTools:ZeroContrast','A contrast must have nonzero rank.');
end
R = V(:,1:df1)';
df2 = glme.DFE;
estimate = R*b;
covariance = R*C*R';
covariance = (covariance+covariance')/2;
[L,notPositiveDefinite] = chol(covariance,'lower');
if notPositiveDefinite
    error('modelTools:NonEstimableContrast',...
        'The contrast covariance must be positive definite on its row space.');
end
z = L\estimate;
fStat = sum(z.^2)/df1;
% Subtracting the lower-tail CDF from 1 rounds small p-values to zero.
pValue = fcdf(fStat,df1,df2,'upper');
rowSign = sign(H*b);
return
