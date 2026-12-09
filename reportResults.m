function reportFile = reportResults(varargin)
% reportResults.m
% Generate an HTML report summarising model results and figures.
% Sam Berens (s.berens@sussex.ac.uk)
% 05/04/2025
%
% reportResults(arg1, arg2, ..., argN)
%
% DESCRIPTION:
%   This function compiles various outputs—such as model details, contrast
%   tables, condition estimates, and figures—into a formatted HTML file.
%   It captures displayed text and saves figure inputs as PNG images.
%   The final HTML report, which uses a
%   black background with green text, is opened in a web browser when no
%   output is requested.
%
% INPUTS:
%   varargin - A variable number of inputs, which may include:
%              - Textual or numeric data (e.g., model summaries, tables).
%              - MATLAB figure objects; these are saved as images and 
%                embedded in the report.
%
% OUTPUT:
%   reportFile - Path to the generated HTML file. Request this output to
%                generate a report without opening a browser.
%
% USAGE EXAMPLE:
%   reportResults(mdl, anovaHs, condEsts, figureHandle);
%
% NOTES:
%   - Non-figure inputs are printed directly, while figures are processed 
%     and saved into a report-specific directory next to the HTML file.
%   - Displayed text is HTML-escaped. Figures and existing file handles
%     remain open; no diary or global display settings are changed.
% 
%% Build a standalone report without changing MATLAB's diary state
stamp = char(datetime('now','Format','yyyyMMddHHmmssSSS'));
[~,suffix] = fileparts(tempname);
baseName = ['ResultsDisp_',stamp,'_',suffix];
reportFile = fullfile(pwd,[baseName,'.html']);
figFolder = [baseName,'_Figs'];
parts = {'<!DOCTYPE html><html><head><meta charset="utf-8">',...
    '<title>Model results</title></head>',...
    '<body style="background-color:#000000;color:#00ff40;font-family:monospace;">'};
for iInputs = 1:nargin
    label = inputname(iInputs);
    if isempty(label)
        label = sprintf('Input%i',iInputs);
    end
    parts{end+1} = ['<h1>',escapeHtml(label),'</h1>']; %#ok<AGROW>
    if isa(varargin{iInputs},'matlab.ui.Figure')
        if ~isfolder(figFolder)
            mkdir(figFolder);
        end
        figName = sprintf('Figure%i.png',iInputs);
        print(varargin{iInputs},fullfile(figFolder,figName),'-dpng');
        parts{end+1} = sprintf('<img src="%s/%s" alt="%s">',...
            figFolder,figName,escapeHtml(label)); %#ok<AGROW>
    else
        % Suppress MATLAB's generated display markup before HTML-escaping
        % user data, so table headers do not show literal <strong> tags.
        output = char(formattedDisplayText(varargin{iInputs},'SuppressMarkup',true));
        parts{end+1} = ['<pre>',escapeHtml(output),'</pre>']; %#ok<AGROW>
    end
end
parts{end+1} = '</body></html>';
fid = fopen(reportFile,'w','n','UTF-8');
if fid == -1
    error('modelTools:ReportWriteFailed','Cannot create report: %s',reportFile);
end
cleanup = onCleanup(@()fclose(fid));
fprintf(fid,'%s',strjoin(parts,newline));
clear cleanup % Close the report before opening it in a browser.
if nargout == 0
    web(reportFile,'-browser');
end
end

function text = escapeHtml(text)
text = strrep(text,'&','&amp;');
text = strrep(text,'<','&lt;');
text = strrep(text,'>','&gt;');
text = strrep(text,'"','&quot;');
end
