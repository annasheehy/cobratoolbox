function model = setFastingConstraints(model, sex, varargin)
% Applies a fasted state (about one day without food) to a whole-body model.
%
% Calls setFeedingFastingConstraints(model, 'fasting') [1], which closes dietary uptake
% and lets organ stores release, and adds the settings needed for a feasible fasted
% model: water and dietary ions stay available, phosphate uptake is open (the models
% have no bone, which holds about 85% of body phosphate [2]), hepatic glycogen can be
% released, and the small intestine takes up choline from blood.
%
% USAGE:
%
%    model = setFastingConstraints(model, sex)
%    model = setFastingConstraints(model, sex, 'aaRelease', 20)
%
% INPUTS:
%    model:      whole-body model (Harvey or Harvetta)
%    sex:        'male' or 'female'
%
% OPTIONAL INPUTS (name-value):
%    aaRelease:  release limit of each amino-acid store, mmol/day (default 40, the
%                smallest value at which Harvetta meets the resting brain ATP demand
%                while brain CO2 export is capped; see setBrainCO2Export)
%    glycogen:   hepatic glycogen release limit, mmol/day (default 969 male, 754
%                female; above the glycogen content of a fed liver, 6-8% of its
%                weight [3])
%    choline:    intestinal choline uptake from blood, mmol/day (default 2 male, 6
%                female; smallest values for a feasible model)
%    ionCaps:    n x 2 cell {reaction, lower bound} for water and dietary ions
%                (default: freely available, -1e6)
%
% OUTPUT:
%    model:      fasted model; the values used are in model.SetupInfo.FastingParams
%
% REFERENCES:
%    [1] Thiele et al. (2020) Mol Syst Biol. https://doi.org/10.15252/msb.20198982
%    [2] Goretti Penido and Alon (2012) Pediatr Nephrol. https://doi.org/10.1007/s00467-012-2175-z
%    [3] Prats et al. (2018) J Biol Chem. https://doi.org/10.1074/jbc.R117.802843
%
% .. Author: - Anna Sheehy, 2026

ions = strcat('Diet_EX_', {'h2o'; 'na1'; 'k'; 'cl'; 'so4'; 'zn2'; 'ca2'; 'cu2'; 'mn2'; 'fe2'; 'fe3'}, '[d]');
p = inputParser;
p.addParameter('aaRelease', 40, @isnumeric);
p.addParameter('glycogen', [], @isnumeric);
p.addParameter('choline', [], @isnumeric);
p.addParameter('ionCaps', [ions, num2cell(-1e6 * ones(numel(ions), 1))], @iscell);
p.parse(varargin{:});
opt = p.Results;
male = strcmpi(sex, 'male');
if isempty(opt.glycogen), opt.glycogen = 969 * male + 754 * ~male; end
if isempty(opt.choline), opt.choline = 2 * male + 6 * ~male; end

model = setFeedingFastingConstraints(model, 'fasting', -opt.aaRelease);
model = changeRxnBounds(model, opt.ionCaps(:, 1), cell2mat(opt.ionCaps(:, 2)), 'l');
model = changeRxnBounds(model, 'Diet_EX_pi[d]', -1e6, 'l');
model = changeRxnBounds(model, 'Liver_sink_glygn2(c)', -opt.glycogen, 'l');
model = changeRxnBounds(model, 'Liver_sink_glygn2(c)', 0, 'u');
model = changeRxnBounds(model, 'sIEC_EX_chol(e)_[bc]', -opt.choline, 'l');
model.SetupInfo.FastingParams = opt;
end
