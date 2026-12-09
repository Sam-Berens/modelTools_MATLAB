function tests = testModelTools
% Run with: results = runtests('tests/testModelTools.m'); assertSuccess(results)
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.TestData.Root = fileparts(fileparts(mfilename('fullpath')));
addpath(testCase.TestData.Root);
rng(8291);
n = 180;
x = linspace(-2,3,n)';
g = repmat([0;1;0],n/3,1);
y = 2 + 0.7*x - 0.3*g + 0.4*x.*g + randn(n,1)*0.2;
testCase.TestData.Model = fitlm(table(x,g,y),'y ~ x*g');
end

function testDefaultContrastsAreFinite(testCase)
[H,X,L] = getTreatWeights();
verifyEqual(testCase,height(H),11);
verifyTrue(testCase,all(cellfun(@(h)all(isfinite(h),'all'),H.H)));
verifyEqual(testCase,size(X.X),[12,18]);
verifyEqual(testCase,size(L.Complexity.X),[12,18]);
end

function testSingleDfContrastTable(testCase)
f = factors({'x','g'},{'lin','bin'},{2,3},[0,0]);
[H,X] = getTreatWeights({'(Intercept)','x','g','x:g'},f);
verifyEqual(testCase,height(H),3);
R = runHCons(testCase.TestData.Model,H);
verifyEqual(testCase,height(R),3);
verifyTrue(testCase,all(isfinite(R.testStat)));
verifyEqual(testCase,size(X.X),[2,4]);
end

function testBinaryOnlyModel(testCase)
f = factors({'a','b'},{'bin','bin'},{2,3},[0,0]);
[H,X,L] = getTreatWeights({'(Intercept)','a','b','a:b'},f);
verifyEqual(testCase,height(H),3);
verifyEqual(testCase,X.X,[1,0,0,0;1,0,1,0;1,1,0,0;1,1,1,1]);
verifyEmpty(testCase,fieldnames(L));
verifySameContrast(testCase,H{'a','H'}{1},[0,1,0,0.5]);
verifySameContrast(testCase,H{'a:b','H'}{1},[0,0,0,1]);
end

function testAbsentEffectsStayAbsentWithDecimalCentres(testCase)
f = factors({'x','z','a','b'},{'lin','lin','bin','bin'},{2,3,4,5},...
    [0.123,2.789,0,0]);
H = getTreatWeights({'(Intercept)','x','z','a','b'},f);
verifyEqual(testCase,height(H),4);
verifyEqual(testCase,H.Properties.RowNames,{'x';'z';'a';'b'});
end

function testMultilevelMarginalContrasts(testCase)
% Independent marginal differences: a has 3 levels, b has 2, x is linear.
f = factors({'a','b','x'},{'bin','bin','lin'},{[2;3],4,5},[0,0,1.3]);
names = {'(Intercept)','a1','a2','b','x','a1:b','a2:b','a1:x',...
    'a2:x','b:x','a1:b:x','a2:b:x'};
H = getTreatWeights(names,f);
verifyEqual(testCase,height(H),7);
verifySameRowSpace(testCase,H{'a','H'}{1},...
    [0,1,0,0,0,0.5,0,1.3,0,0,0.65,0;...
     0,0,1,0,0,0,0.5,0,1.3,0,0,0.65]);
verifySameContrast(testCase,H{'b','H'}{1},...
    [0,0,0,1,0,1/3,1/3,0,0,1.3,1.3/3,1.3/3]);
verifySameRowSpace(testCase,H{'a:b','H'}{1},...
    [0,0,0,0,0,1,0,0,0,0,1.3,0;...
     0,0,0,0,0,0,1,0,0,0,0,1.3]);
end

function testContinuousCentreIsNotHalved(testCase)
f = factors({'x','g'},{'lin','bin'},{2,3},[4,0]);
H = getTreatWeights({'(Intercept)','x','g','x:g'},f);
verifySameContrast(testCase,H{'g','H'}{1},[0,0,1,4]);
end

function testMultipleContinuousCentres(testCase)
f = factors({'x','xx','g'},{'lin','LIN','bin'},{2,3,4},[2,3,0]);
names = {'(Intercept)','x','xx','g','x:xx','x:g','xx:g','x:xx:g'};
[H,X,L] = getTreatWeights(names,f);
verifySameContrast(testCase,H{'g','H'}{1},[0,0,0,1,0,2,3,6]);
verifySameContrast(testCase,H{'x','H'}{1},[0,1,0,0,3,0.5,0,1.5]);
verifyEqual(testCase,X.X,[1,2,3,0,6,0,0,0;1,2,3,1,6,2,3,6]);
verifyTrue(testCase,isreal(L.x.X));
verifyTrue(testCase,isnan(L.x.X(2,5)));
end

function testLinearOnlyModel(testCase)
f = factors({'x'},{'lin'},{2},2);
[H,X,L] = getTreatWeights({'(Intercept)','x'},f);
verifyEqual(testCase,height(H),1);
verifyEqual(testCase,X.X,[1,2]);
verifyEqual(testCase,X.Properties.RowNames,{'Overall'});
verifyTrue(testCase,isnan(L.x.X(1,2)));
end

function testNoncontiguousMainEffectColumns(testCase)
names = {'(Intercept)','x','x:g','g'};
S = getXtermStruct(names);
verifyEqual(testCase,S{3},[2;4]);
X = addXterms([1,2,3],S);
verifyEqual(testCase,X,[1,2,6,3]);
f = factors({'x','g'},{'lin','bin'},{2,4},[2,0]);
[H,C] = getTreatWeights(names,f);
verifySameContrast(testCase,H{'g','H'}{1},[0,0,2,1]);
verifyEqual(testCase,C.X,[1,2,0,0;1,2,2,1]);
end

function testAddXtermsPreservesFullWeights(testCase)
S = getXtermStruct({'(Intercept)','x','g','x:g'});
X = [1,2,3,91];
verifyEqual(testCase,addXterms(X,S),X);
verifyEqual(testCase,addXterms([1,2,3],S),[1,2,3,6]);
end

function testMissingMainEffectIsRejected(testCase)
verifyError(testCase,@()getXtermStruct({'(Intercept)','x','x:g'}),...
    'modelTools:MissingMainEffect');
end

function testFactorValidation(testCase)
f = factors({'x','g'},{'lin','bin'},{2,3},[0,0]);
f(1).centre = [];
verifyError(testCase,@()getTreatWeights({'(Intercept)','x','g','x:g'},f),...
    'modelTools:InvalidCentre');
f(1).centre = 0;
f(2).coefs = 2;
verifyError(testCase,@()getTreatWeights({'(Intercept)','x','g','x:g'},f),...
    'modelTools:InvalidFactorCoefficients');
end

function testFContrastMatchesMATLAB(testCase)
mdl = testCase.TestData.Model;
H = [0,1,0,0;0,0,1,0];
[p,F] = runFCon(H,mdl);
[pRef,FRef] = coefTest(mdl,H);
verifyEqual(testCase,F,FRef,'RelTol',1e-10);
verifyEqual(testCase,p,pRef,'AbsTol',1e-12);
end

function testRedundantContrastRows(testCase)
mdl = testCase.TestData.Model;
[p,F,df1] = runFCon([0,1,0,0;0,2,0,0;0,0,0,0],mdl);
[pRef,FRef] = coefTest(mdl,[0,1,0,0]);
verifyEqual(testCase,df1,1);
verifyEqual(testCase,F,FRef,'RelTol',1e-10);
verifyEqual(testCase,p,pRef,'AbsTol',1e-12);
R = runHCons(mdl,table({[0,1,0,0;0,-2,0,0]},'VariableNames',{'H'}));
verifyGreaterThan(testCase,R.testStat,0);
end

function testFUpperTailDoesNotCancel(testCase)
mdl = struct('Coefficients',table([0;10],'VariableNames',{'Estimate'}),...
    'CoefficientCovariance',eye(2),'DFE',1000);
p = runFCon([0,1],mdl);
verifyGreaterThan(testCase,p,0);
verifyLessThan(testCase,p,1e-20);
verifyError(testCase,@()runFCon([0,0],mdl),'modelTools:ZeroContrast');
end

function testUnnamedAndNumericContrastTables(testCase)
mdl = testCase.TestData.Model;
R = runHCons(mdl,table([0,1,0,0;0,0,1,0],'VariableNames',{'H'}));
verifyEqual(testCase,height(R),2);
verifyTrue(testCase,all(isfinite(R.pValue)));
end

function testEstimatesMatchMATLAB(testCase)
mdl = testCase.TestData.Model;
x = [-1;0;2]; g = [0;1;1];
[X,est,lo,hi] = getXEUL(mdl,1,x,g);
[ref,ci] = predict(mdl,table(x,g));
verifyEqual(testCase,X,[ones(3,1),x,g,x.*g]);
verifyEqual(testCase,est,ref,'AbsTol',1e-12);
verifyEqual(testCase,[lo,hi],ci,'AbsTol',1e-12);
verifyError(testCase,@()getXEUL(mdl,1,2,3,4,5),...
    'modelTools:InvalidPredictorCount');
end

function testFullWeightsArePreservedByPrediction(testCase)
mdl = testCase.TestData.Model;
[X,e] = getXEUL(mdl,1,2,3,91);
verifyEqual(testCase,X,[1,2,3,91]);
verifyEqual(testCase,e,X*mdl.Coefficients.Estimate,'AbsTol',1e-12);
end

function testDecreasingInverseLink(testCase)
mdl = struct('NumCoefficients',2,'CoefficientNames',{{'(Intercept)','x'}},...
    'Coefficients',table([2;0],'VariableNames',{'Estimate'}),...
    'CoefficientCovariance',eye(2)*0.01,'DFE',100,...
    'Link',struct('Inverse',@(eta)1./eta));
[~,est,lo,hi] = getXEUL(mdl,1,0);
verifyEqual(testCase,est,0.5,'AbsTol',1e-12);
verifyLessThan(testCase,lo,est);
verifyGreaterThan(testCase,hi,est);
end

function testUnnamedConditionEstimates(testCase)
R = getCondEsts(testCase.TestData.Model,table([1,0,0,0;1,1,1,1],...
    'VariableNames',{'X'}));
verifyEqual(testCase,height(R),2);
verifyTrue(testCase,all(isfinite(R.est)));
end

function testAutomaticLinearEstimates(testCase)
mdl = testCase.TestData.Model;
f = factors({'x','g'},{'lin','bin'},{2,3},[0,0]);
[~,X,L] = getTreatWeights(mdl.CoefficientNames,f);
[C,E] = getCondEsts(mdl,X,L);
verifyEqual(testCase,height(C),2);
verifyEqual(testCase,height(E.x),200);
verifyEqual(testCase,min(E.x.value),-2,'AbsTol',1e-12);
verifyEqual(testCase,max(E.x.value),3,'AbsTol',1e-12);
g = E.x.X(:,3); x = E.x.value;
[ref,ci] = predict(mdl,table(x,g));
verifyEqual(testCase,E.x.est,ref,'AbsTol',1e-12);
verifyEqual(testCase,E.x.Ci95,ci,'AbsTol',1e-12);
end

function testExplicitLinearValuesAndOtherCentres(testCase)
f = factors({'x','z','g'},{'lin','lin','bin'},{2,3,4},[2,3,0]);
names = {'(Intercept)','x','z','g','x:z','x:g','z:g','x:z:g'};
[~,~,L] = getTreatWeights(names,f);
mdl = struct('NumCoefficients',8,'CoefficientNames',{names},...
    'Coefficients',table((1:8)','VariableNames',{'Estimate'}),...
    'CoefficientCovariance',eye(8),'DFE',100);
E = getLinEsts(mdl,L,struct('x',[-2;4],'z',[-1;2]));
verifyEqual(testCase,E.x.X(:,5),E.x.value*3);
verifyEqual(testCase,E.x.X(:,8),E.x.value.*E.x.X(:,4)*3);
verifyTrue(testCase,all(isfinite(E.x.est)));
verifyTrue(testCase,all(isfinite(E.z.est)));
end

function testObservedDiscreteValuesAndExclusions(testCase)
x = [0;0;1;1;2;2;99];
y = [0;0.1;0.8;1.2;2.1;1.9;0];
mdl = fitlm(table(x,y),'y ~ x','Exclude',7);
f = factors({'x'},{'lin'},{2},1);
[~,~,L] = getTreatWeights(mdl.CoefficientNames,f);
E = getLinEsts(mdl,L);
verifyEqual(testCase,E.x.value,[0;1;2]);
verifyEqual(testCase,E.x.condition,repmat({'Overall'},3,1));
E = getLinEsts(compact(mdl),L,struct('x',[-1;1]));
verifyEqual(testCase,E.x.value,[-1;1]);
end

function testGeneralizedLinearPredictions(testCase)
n = 120;
x = linspace(-1,1,n)';
g = repmat([0;1],n/2,1);
y = exp(1 + 0.2*x + 0.1*g + 0.15*x.*g + 0.05*randn(n,1));
mdl = fitglm(table(x,g,y),'y ~ x*g','Distribution','gamma','Link','log');
T = table([-0.5;0.5],[0;1],'VariableNames',{'x','g'});
[~,est,lo,hi] = getXEUL(mdl,1,T.x,T.g);
[ref,ci] = predict(mdl,T);
verifyEqual(testCase,est,ref,'AbsTol',1e-12);
verifyEqual(testCase,[lo,hi],ci,'AbsTol',1e-10);
end

function testReportEscapesTextAndKeepsFilesOpen(testCase)
folder = tempname; mkdir(folder);
oldFolder = cd(folder);
cleanup = onCleanup(@()cd(oldFolder));
fid = fopen('keep-open.txt','w');
closeFile = onCleanup(@()fclose(fid));
message = 'p < 0.05 & x > 2';
file = reportResults(message);
html = fileread(file);
verifyTrue(testCase,contains(html,'p &lt; 0.05 &amp; x &gt; 2'));
verifyGreaterThan(testCase,fprintf(fid,'still open'),0);
verifyFalse(testCase,isfile('temp.txt'));
end

function f = factors(names,coding,coefs,centres)
f = struct('name',names,'coding',coding,'coefs',coefs,...
    'centre',num2cell(centres));
end

function verifySameContrast(testCase,actual,expected)
verifyEqual(testCase,actual/norm(actual),expected/norm(expected),...
    'AbsTol',1e-12);
end

function verifySameRowSpace(testCase,actual,expected)
verifyEqual(testCase,rank(actual),rank(expected));
verifyEqual(testCase,pinv(actual)*actual,pinv(expected)*expected,...
    'AbsTol',1e-12);
end
