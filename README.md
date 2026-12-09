# modelTools for MATLAB

This repository contains a collection of MATLAB functions for performing contrast analysis on treatment-coded statistical models. The toolbox enables users to construct design matrices, compute contrast and condition weight matrices, run hypothesis tests (t-tests and F-tests), and generate detailed HTML reports summarizing model results.

## Overview

The functions in this toolbox are designed to help researchers and data analysts work with generalized linear models (GLMs) and ANOVA frameworks. Key capabilities include:

- **Design Matrix Construction:** Build design matrices that encode experimental conditions and interactions.
- **Contrast Computation:** Compute contrast matrices for main effects and interactions from treatment-coded models.
- **Hypothesis Testing:** Execute t-tests and F-tests based on computed contrasts to assess model effects.
- **Condition Estimates:** Generate predicted responses and 95% confidence intervals for each experimental condition.
- **Reporting:** Produce an HTML report summarizing model outputs, contrasts, and figures.

## Repository Contents

- **getTreatWeights.m**  
  Computes contrast matrices and condition weight vectors based on a treatment-coded model.  
  *(See documentation within the file for detailed usage and examples.)*

- **addXterms.m**  
  Augments a design matrix with interaction terms by computing element-wise products of main effect columns.

- **runFCon.m**  
  Computes F contrast test statistics (and corresponding p-values, degrees of freedom, and effect direction) for a specified contrast matrix and fitted model.

- **getXtermStruct.m**  
  Parses coefficient names to determine the structure of interactions, identifying which terms are main effects versus interactions.

- **getXEUL.m**  
  Constructs a design matrix from provided predictors, computes estimated responses, and derives 95% confidence intervals (CIs) from a fitted model.

- **runHCons.m**  
  Applies hypothesis contrasts to a fitted model and augments a table of contrast matrices with test types, statistics, and p-values.

- **getCondEsts.m**  
  Calculates condition estimates and corresponding 95% CIs for each experimental condition based on a fitted model.

- **getLinEsts.m**
  Calculates estimates and 95% CIs across each linear predictor's observed range, for every binary-coded condition. Other linear predictors remain at their specified centres.

- **runExample.m**  
  Provides a complete, integrated example pipeline that demonstrates how to use the toolbox. This script:
  - Generates a synthetic model and factor structure.
  - Computes ANOVA contrast vectors and condition weights.
  - Runs hypothesis tests and computes condition estimates.
  - Plots the effect of a continuous predictor.
  - Generates an HTML report summarizing the analysis.

- **reportResults.m**  
  Generates an HTML report that compiles model summaries, contrast tables, condition estimates, and figures into a single, formatted document.

## Getting Started

### Prerequisites

- **MATLAB with Statistics and Machine Learning Toolbox:** Required for model fitting, distribution functions, and the regression tests. The current fixes have been tested with MATLAB R2024b.
- **Operating System:** Compatible with Windows, macOS, and Linux.

### Installation

1. Clone or download this repository to your local machine.
2. Add the repository folder to your MATLAB path:
   ```matlab
   addpath('path/to/repository');
   ```
3. Navigate to the repository directory within MATLAB.

### Running the Example

To see a full demonstration of the analysis pipeline, run the following command in MATLAB:
```matlab
runExample;
```
This will execute a synthetic analysis pipeline that:
- Generates an example model and factor structure.
- Computes contrast matrices and condition weight matrices.
- Applies hypothesis testing and computes condition estimates.
- Plots the effect of the continuous predictor.
- Produces an HTML report summarizing all the results.

To generate the report without opening a browser, use `reportFile = runExample();`. The same optional output is available from `reportResults`.

## Contrasts and continuous estimates

The existing two-input calls remain supported. To also compute continuous estimates, pass the `linXs` templates to `getCondEsts` and request its second output:

```matlab
[anovaHs, condXs, linXs] = getTreatWeights(mdl.CoefficientNames, factorStruct);
anovaHs = runHCons(mdl, anovaHs);
[condEsts, linEsts] = getCondEsts(mdl, condXs, linXs);
```

For a linear factor named `Age`, `linEsts.Age` is a table with `condition`, `value`, `X`, `est`, and `Ci95` variables. Values are inferred from the fitted model: up to 100 distinct observed values are retained; larger domains use 100 equally spaced points from the observed minimum to maximum. Excluded and missing observations are omitted. Each binary-coded condition gets its own curve, with other linear factors held at their `.centre` values. The existing `condEsts` output still contains estimates at those centres.

You can also call the new function directly, and optionally override the domain:

```matlab
linEsts = getLinEsts(mdl, linXs);
values.Age = (-2:0.1:2)';
linEsts = getLinEsts(mdl, linXs, values);
% Equivalently:
[condEsts, linEsts] = getCondEsts(mdl, condXs, linXs, values);
```

Both centres and domains use **model units**. For example, if the model uses `ageZ`, specify z scores rather than raw ages or age-group indices. Explicit domains also allow estimates from compact models that no longer contain training data.

Contrasts average equally across the levels of binary-coded factors outside the effect being tested, and evaluate other continuous factors at their centres. Each non-intercept main-effect coefficient must be assigned to exactly one factor; the model must contain an intercept and all main-effect components of its interactions. `bin` denotes treatment/dummy coding, including multiple columns for factors with more than two levels. These contrasts are defined by the supplied factor structure and averaging rules; they need not match every hypothesis in MATLAB's default `anova` output.

Estimates and confidence limits are on the response scale, using the model's inverse link. For mixed models these are fixed-effect (population) predictions. The confidence limits describe uncertainty in the mean response, rather than prediction intervals for individual observations.

`linXs` remains available for inspecting weights. With interacting continuous predictors, replacing every `NaN` with the same value cannot encode the required products with other centres. Use `getLinEsts`, which recomputes interactions correctly. Full weight matrices passed to `addXterms` or `getXEUL` are preserved, so deliberate marginal weights remain supported.

## Regression tests

```matlab
results = runtests('tests/testModelTools.m');
assertSuccess(results);
```

The tests cover contrast construction, multilevel factors, nonzero continuous centres, interacting continuous predictors, coefficient ordering, redundant hypotheses, small p-values, confidence limits, automatic continuous estimates, and report output. Numerical results are checked against MATLAB's `coefTest` and `predict`.

An optional integration check runs the complete MidLifeAPOE analysis, including its plots, and compares all contrasts and condition/continuous estimates with MATLAB:

```matlab
addpath('tests');
[summary, reportFile] = validateMidLifeAPOE('/path/to/MidLifeAPOE_ObjectMST');
```

This requires that project's saved `mdlF.mat` and its `barwitherr` plotting dependency. A combined analysis report is generated in a temporary folder, with its path returned in `reportFile`; no files are written to the external project by default. Supply a second argument to choose another report folder.

## Correctness fixes (December 2026)

- Fixed empty `anovaHs` tables introduced by commit `aa83020` (22 January 2026). `getTreatWeights` passed a full-width matrix with uncomputed interaction columns to `addXterms`, which preserved those columns. The resulting `NaN` contrasts were silently dropped. Interactions are now explicitly rebuilt from main effects.
- Corrected continuous-covariate centring in contrasts: previously, a requested centre could effectively become half that value. Products of multiple continuous centres and overlapping coefficient names are also handled correctly.
- Kept contrast matrices in a cell table variable, including when all effects have one degree of freedom. Unnamed contrast and condition tables, linear-only models, and interleaved coefficient orders are supported. Input validation catches unassigned or duplicate factor coefficients and missing interaction components.
- Made F tests handle redundant contrast rows without a singular matrix inverse, and compute small p-values using the upper-tail distribution directly. Zero-rank and non-estimable hypotheses raise explicit errors.
- Corrected confidence-limit ordering for decreasing inverse links, rejected excess predictor inputs, and avoided allocating a full prediction covariance matrix when only its diagonal is needed.
- Fixed report text escaping and avoided shared temporary diary files, overwritten figure names, and closing unrelated file handles or figures.

## Documentation

The header of each function file includes detailed documentation and usage examples. Open any file in MATLAB to view the inline help.

## Contributing

Contributions, suggestions, and improvements are welcome! Please fork the repository and submit a pull request with your changes.

## License

This project is licensed under the [CC BY 4.0 License](https://creativecommons.org/licenses/by/4.0/legalcode.en).
You are free to share and adapt the material under the following terms:
- **Attribution:** You must give appropriate credit, provide a link to the license, and indicate if changes were made.
- **No additional restrictions:** You may not apply legal terms or technological measures that legally restrict others from doing anything the license permits.

## Contact
For questions or feedback, please contact Sam Berens at [s.berens@sussex.ac.uk](mailto:s.berens@sussex.ac.uk).
