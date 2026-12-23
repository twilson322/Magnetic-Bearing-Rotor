function runStudy(name)
%RUNSTUDY Run one study ('campbell', 'sensitivity', 'lift', 'runup', 'step', 'map', 'flexible',
%   'cancel', 'drop' or 'identify') with the default parameters and save its result to
%   results/<name>.mat.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
parameters = amb.defaultParameters();
amb.validateParameters(parameters);
switch name
    case 'campbell'
        result = amb.analysis.campbellStudy(parameters);
    case 'sensitivity'
        result = amb.analysis.sensitivityStudy(parameters);
    case 'lift'
        result = amb.analysis.liftStudy(parameters);
    case 'runup'
        result = amb.analysis.runupStudy(parameters);
    case 'step'
        result = amb.analysis.stepStudy(parameters);
    case 'map'
        result = amb.analysis.gainMapStudy(parameters);
    case 'flexible'
        result = amb.analysis.flexibleStudy(parameters);
    case 'cancel'
        result = amb.analysis.cancelStudy(parameters);
    case 'drop'
        result = amb.analysis.dropStudy(parameters);
    case 'identify'
        result = amb.analysis.identifyStudy(parameters);
    otherwise
        error('amb:unknownStudy', 'unknown study "%s"', name);
end
results = fullfile(root, 'results');
if ~exist(results, 'dir')
    mkdir(results);
end
saved = struct('result', {result}, 'p', parameters);
save('-v7', fullfile(results, [name, '.mat']), '-struct', 'saved');
fprintf('saved results/%s.mat\n', name);
end
