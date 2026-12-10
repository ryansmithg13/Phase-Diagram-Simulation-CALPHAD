function export_fe_c_eutectoid()
%EXPORT_FE_C_EUTECTOID Pearlite composition on the cementite diagram.
%   Graphite is left out, so the carbon-rich phase is cementite. The
%   eutectoid is the three-phase invariant from binary_invariants. The
%   middle atom fraction is the austenite, which is the pearlite composition.
%   No composition is typed in.

    if exist('OCTAVE_VERSION', 'builtin')
        fprintf('Interpreter: GNU Octave %s\n', OCTAVE_VERSION);
    else
        fprintf('Interpreter: MATLAB %s\n', version);
    end
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    addpath(fullfile(here, 'examples'));
    database = fe_c_assessed();
    phases = {'BCC_A2', 'FCC_A1', 'CEMENTITE_D011'};
    temperatures = 900:40:1100;
    options = calphad.data_model.solver_options('grid_n', 41);
    invariants = calphad.equilibrium.binary_invariants( ...
        database, 'C', temperatures, phases, options);
    picked = [];
    for k = 1:numel(invariants)
        if strcmp(invariants(k).kind, 'eutectoid') && ~isempty(strfind(invariants(k).name, 'CEMENTITE'))
            picked = invariants(k);
            break
        end
    end
    if isempty(picked)
        error('calphad:NoEutectoid', 'No ferrite-austenite-cementite eutectoid was found.');
    end
    out = fullfile(here, 'examples', 'fe_c_eutectoid.csv');
    fid = fopen(out, 'w');
    fprintf(fid, 'T_K,x_ferrite,x_austenite,x_cementite,gap_J_mol,name\n');
    fprintf(fid, '%.4f,%.10g,%.10g,%.10g,%.6g,%s\n', ...
        picked.T, picked.x(1), picked.x(2), picked.x(3), picked.gap, picked.name);
    fclose(fid);
    fprintf('Eutectoid %s at %.3f K, austenite x_C = %.8g\n', picked.name, picked.T, picked.x(2));
    fprintf('Wrote %s\n', out);
end
