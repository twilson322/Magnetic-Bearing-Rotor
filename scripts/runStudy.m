function runStudy(name)
%RUNSTUDY Run one study ('campbell', 'sensitivity', 'lift', 'runup', 'step', 'map', 'flexible',
%   'cancel', 'drop' or 'identify') with the default parameters and save its result to results/<name>.mat.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
p = amb.defaultParameters();
amb.validateParameters(p);
switch name
    case 'campbell'
        result = amb.analysis.campbellStudy(p);
    case 'sensitivity'
        result = amb.analysis.sensitivityStudy(p);
    case 'lift'
        result = amb.analysis.liftStudy(p);
    case 'runup'
        result = amb.analysis.runupStudy(p);
    case 'step'
        result = amb.analysis.stepStudy(p);
    case 'map'
        result = amb.analysis.gainMapStudy(p);
    case 'flexible'
        result = amb.analysis.flexibleStudy(p);
    case 'cancel'
        result = amb.analysis.cancelStudy(p);
    case 'drop'
        result = amb.analysis.dropStudy(p);
    case 'identify'
        result = amb.analysis.identifyStudy(p);
    otherwise
        error('amb:unknownStudy', 'unknown study "%s"', name);
end
results = fullfile(root, 'results');
if ~exist(results, 'dir')
    mkdir(results);
end
save('-v7', fullfile(results, [name, '.mat']), 'result', 'p');
fprintf('saved results/%s.mat\n', name);
end
