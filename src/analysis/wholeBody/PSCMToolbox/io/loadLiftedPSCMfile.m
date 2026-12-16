function model = loadLiftedPSCMfile(name, saveDir)
% Loads a whole-body model with its coupling constraints reformulated for quadratic programs.
%
% Quadratic programs on Harvey and Harvetta (e.g. calculateModelBMR) converge only after the
% coupling constraints are reformulated (liftCouplingConstraints [1]), which takes about
% 15 min per model. Lifting changes only the coupling constraints, so the lifted model is
% saved once in saveDir and loaded from there afterwards. It is lifted again only if the
% model loaded by loadPSCMfile changes (e.g. a new version). Models built from the lifted
% model (persWBM, setFastingConstraints, ...) keep the reformulation.
%
% USAGE:
%
%    model = loadLiftedPSCMfile('Harvey')
%    model = loadLiftedPSCMfile('Harvetta', saveDir)
%
% INPUTS:
%    name:       'Harvey', 'Harvetta' or another name accepted by loadPSCMfile
%
% OPTIONAL INPUTS:
%    saveDir:    folder for the lifted models (default: folder liftedWBMs in the MATLAB
%                user folder, userpath)
%
% OUTPUT:
%    model:      lifted model
%
% REFERENCES:
%    [1] Sun et al. (2013) BMC Bioinformatics. https://doi.org/10.1186/1471-2105-14-240
%
% .. Author: - Anna Sheehy, 2026

if nargin < 2 || isempty(saveDir)
    saveDir = fullfile(char(userpath), 'liftedWBMs');
end
if ~exist(saveDir, 'dir'), mkdir(saveDir); end
file = fullfile(saveDir, [name '_lifted.mat']);

raw = loadPSCMfile(name);
source = fingerprint(raw);   % identifies the unlifted model the saved file was made from
if exist(file, 'file')
    saved = load(file, 'model', 'source');
    if isequal(saved.source, source)
        model = saved.model;
        return
    end
    fprintf('%s has changed since it was lifted; lifting again.\n', name);
end
model = liftCouplingConstraints(raw, 1e4, 0);
save(file, 'model', 'source', '-v7.3');
fprintf('Lifted %s saved in %s\n', name, file);
end

function f = fingerprint(model)
% size, stoichiometry and bounds of a model
f = [numel(model.rxns), numel(model.mets), nnz(model.S), full(sum(abs(model.S(:)))), ...
    sum(model.lb), sum(model.ub)];
end
