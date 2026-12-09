function linEsts = getLinEsts(mdl,linXs,values)
% getLinEsts Compute response estimates for each linearly coded predictor.
%
% linEsts = getLinEsts(mdl, linXs)
% linEsts = getLinEsts(mdl, linXs, values)
%
% linXs is the third output of getTreatWeights. For each linear factor,
% this function varies that predictor for every binary-coded condition,
% holding other linear factors at their specified centres. Interactions
% are recomputed from main effects; replacing all template NaNs directly
% is incorrect when an interaction includes another continuous predictor.
%
% By default, use the sorted observed values if there are at most 100;
% otherwise use 100 equally spaced points across the observed range.
% Values are in MODEL units (e.g., z scores for a standardized predictor).
% Set values.FactorName to a numeric vector to override this domain. This
% also supports compact models that do not retain their training data.
%
% Each linEsts.FactorName table has variables:
%   condition - the corresponding condXs row name
%   value     - the linear predictor value
%   X         - the full fixed-effect design weights
%   est       - the estimated response, on the response scale
%   Ci95      - lower and upper 95% confidence limits for the mean response
%
% Mixed-model estimates are population (fixed-effect) predictions, without
% subject-specific random effects or prediction-interval uncertainty.

if nargin < 3
    values = struct();
end
if ~isstruct(linXs) || ~isscalar(linXs) || ...
        ~isstruct(values) || ~isscalar(values)
    error('modelTools:InvalidLinearInputs','linXs and values must be scalar structures.');
end
names = fieldnames(linXs);
if any(~ismember(fieldnames(values),names))
    error('modelTools:UnknownLinearFactor',...
        'Each values field must name a factor in linXs.');
end
coefNames = cellstr(mdl.CoefficientNames);
terms = getXtermStruct(coefNames);
simpleIdx = find(cellfun(@numel,terms)==1);
linEsts = struct();
for iFactor = 1:numel(names)
    name = names{iFactor};
    template = linXs.(name);
    if ~istable(template) || ~ismember('X',template.Properties.VariableNames) || ...
            isempty(template.X) || size(template.X,2) ~= numel(coefNames)
        error('modelTools:InvalidLinearTemplate',...
            'Each linear template must contain full model weights in X.');
    end
    variedIdx = simpleIdx(all(isnan(template.X(:,simpleIdx)),1));
    if numel(variedIdx) ~= 1
        error('modelTools:InvalidLinearTemplate',...
            'Each linear template must identify exactly one varying main effect.');
    end
    if isfield(values,name)
        domain = values.(name);
    else
        domain = observedValues(mdl,coefNames{variedIdx},variedIdx);
        domain = unique(domain(isfinite(domain)));
        if numel(domain) > 100
            domain = linspace(min(domain),max(domain),100)';
        end
    end
    validateattributes(domain,{'numeric'},...
        {'real','finite','vector','nonempty'},mfilename,['values.',name]);
    domain = domain(:);
    nValues = numel(domain);
    nConditions = height(template);
    % Group rows by condition, with the predictor varying within each.
    X = repelem(template.X(:,simpleIdx),nValues,1);
    X(:,simpleIdx==variedIdx) = repmat(domain,nConditions,1);
    X = addXterms(X,terms);
    inputs = num2cell(X,1);
    [~,est,low,upp] = getXEUL(mdl,inputs{:});
    labels = template.Properties.RowNames;
    if isempty(labels)
        labels = cellstr("Condition" + (1:nConditions)');
    end
    condition = repelem(labels,nValues,1);
    value = repmat(domain,nConditions,1);
    linEsts.(name) = table(condition,value,X,est,[low,upp],...
        'VariableNames',{'condition','value','X','est','Ci95'});
end
end

function domain = observedValues(mdl,coefName,coefIdx)
% Mixed models expose the exact fitted design matrix. For fitlm/fitglm,
% a simple continuous coefficient is also the name of its source variable.
if ismethod(mdl,'designMatrix') && ...
        (isa(mdl,'LinearMixedModel') || isa(mdl,'GeneralizedLinearMixedModel'))
    design = designMatrix(mdl);
    domain = design(:,coefIdx);
elseif (isprop(mdl,'Variables') || (isstruct(mdl) && isfield(mdl,'Variables'))) && ...
        ismember(coefName,mdl.Variables.Properties.VariableNames)
    domain = mdl.Variables.(coefName);
    if isprop(mdl,'ObservationInfo')
        used = ~mdl.ObservationInfo.Excluded & ~mdl.ObservationInfo.Missing;
        domain = domain(used);
    end
else
    error('modelTools:MissingPredictorValues',...
        ['Cannot infer values for coefficient "%s". Supply its domain ',...
        'in the values structure using the factor name.'],coefName);
end
if ~isnumeric(domain) || ~isreal(domain)
    error('modelTools:InvalidLinearPredictor',...
        'The varying predictor must be a real numeric variable.');
end
end
