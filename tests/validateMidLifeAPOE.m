function [summary,reportFile] = validateMidLifeAPOE(repoPath,reportFolder)
% Validate the complete external analysis and compare against MATLAB.
%
% addpath('tests');
% summary = validateMidLifeAPOE('/path/to/MidLifeAPOE_ObjectMST');
%
% Requires its saved mdlF.mat and plotting dependency barwitherr. Reports
% are written to a temporary folder by default; figures are hidden and
% closed. Supply reportFolder to keep the report in a chosen location.

if nargin < 2
    reportFolder = tempname;
end

toolboxRoot = fileparts(fileparts(mfilename('fullpath')));
oldPath = path;
oldFolder = pwd;
oldVisibility = get(groot,'DefaultFigureVisible');
cleanup = onCleanup(@()restoreState(oldPath,oldFolder,oldVisibility));
addpath(toolboxRoot,'-begin');
cd(repoPath);
set(groot,'DefaultFigureVisible','off');
[m0,m1,m2,reportFile] = runAll_mdlF(false,reportFolder);
assert(isfile(reportFile),'The analysis report was not generated.');
models = {m0;m1;m2};
model = {'mdlF0';'mdlF1';'mdlF2'};
contrastCount = zeros(3,1);
conditionCount = zeros(3,1);
ageEstimateCount = zeros(3,1);
maxFError = zeros(3,1);
maxPError = zeros(3,1);
maxPredictionError = zeros(3,1);
maxCIError = zeros(3,1);
for iModel = 1:3
    result = models{iModel};
    mdl = result.glme;
    contrastCount(iModel) = height(result.anovaHs);
    conditionCount(iModel) = height(result.condEsts);
    assert(contrastCount(iModel)==7,'Expected seven factorial contrasts.');
    for iH = 1:contrastCount(iModel)
        H = result.anovaHs.H{iH};
        [p,F,df1,df2] = runFCon(H,mdl);
        [pRef,FRef,df1Ref,df2Ref] = coefTest(mdl,H,zeros(size(H,1),1),...
            'DFMethod','residual');
        assert(df1==df1Ref && df2==df2Ref,'Degrees of freedom differ.');
        maxFError(iModel) = max(maxFError(iModel),abs(F-FRef));
        maxPError(iModel) = max(maxPError(iModel),abs(p-pRef));
        assert(abs(F-FRef)<1e-8*max(1,FRef),'F test differs from MATLAB.');
        assert(abs(p-pRef)<1e-10,'p value differs from MATLAB.');
    end
    [C,E] = getCondEsts(mdl,result.condXs,result.linXs);
    ageEstimateCount(iModel) = height(E.Age);
    curves = [{table(result.condXs.X,C.est,C.Ci95,...
        'VariableNames',{'X','est','Ci95'})};struct2cell(E)];
    for iCurve = 1:numel(curves)
        curve = curves{iCurve};
        % Construct new predictor data independently of getXEUL, including
        % the categorical dosage predictor used by mdlF2.
        data = mdl.Variables(ones(height(curve),1),:);
        data.ageZ = curve.X(:,2);
        if iModel == 3
            labels = categories(data.doseF);
            code = 1 + curve.X(:,3:4)*[1;2];
            data.doseF = categorical(code,1:numel(labels),labels);
            data.target = curve.X(:,5);
            data.lure = curve.X(:,6);
        else
            if iModel == 1
                data.e4 = curve.X(:,3);
            else
                data.doseL = curve.X(:,3);
            end
            data.target = curve.X(:,4);
            data.lure = curve.X(:,5);
        end
        [prediction,ci] = predict(mdl,data,'Conditional',false,...
            'DFMethod','residual');
        maxPredictionError(iModel) = max(maxPredictionError(iModel),...
            max(abs(curve.est-prediction)));
        maxCIError(iModel) = max(maxCIError(iModel),...
            max(abs(curve.Ci95-ci),[],'all'));
        assert(maxPredictionError(iModel)<1e-10,'Prediction differs from MATLAB.');
        assert(maxCIError(iModel)<1e-10,'Confidence limits differ from MATLAB.');
    end
end
summary = table(model,contrastCount,conditionCount,ageEstimateCount,...
    maxFError,maxPError,maxPredictionError,maxCIError);
disp(summary);
end

function restoreState(oldPath,oldFolder,oldVisibility)
close all;
cd(oldFolder);
path(oldPath);
set(groot,'DefaultFigureVisible',oldVisibility);
end
