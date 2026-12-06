function plot_ag_cu()
%PLOT_AG_CU Ag-Cu diagram from the NIST solder-database coefficients.
%   Unary and interaction parameters are ag_cu_assessed. The same line
%   and closed-marker style as the Fe-C figure is used. No coefficient
%   and no temperature is inserted by hand.

    if exist('OCTAVE_VERSION', 'builtin')
        fprintf('Interpreter: GNU Octave %s\n', OCTAVE_VERSION);
        graphics_toolkit('gnuplot');
    else
        fprintf('Interpreter: MATLAB %s\n', version);
    end

    database = ag_cu_assessed();
    phases = {'LIQUID', 'FCC_A1'};
    temperatures = 700:10:1500;
    options = calphad.data_model.solver_options('grid_n', 61);
    diagram = calphad.equilibrium.map_binary(database, 'CU', temperatures, phases, options);
    invariants = calphad.equilibrium.binary_invariants(database, 'CU', temperatures, phases, options);
    if isempty(invariants)
        fprintf('Ag-Cu invariants: none\n');
    else
        for k = 1:numel(invariants)
            fprintf('Ag-Cu %s at %.2f K, x_Cu = %.6g %.6g %.6g, tangent gap %.6g J/mol\n', ...
                invariants(k).name, invariants(k).T, ...
                invariants(k).x(1), invariants(k).x(2), invariants(k).x(3), invariants(k).gap);
        end
    end
    if isempty(diagram.ties)
        error('plot:ag_cu', 'The Ag-Cu hull returned no tie-lines, so no boundary was drawn.');
    end
    out = fullfile(fileparts(mfilename('fullpath')), 'examples', 'ag_cu_diagram.png');
    plot_binary_diagram(diagram, invariants, 'Ag', 'Cu', 'copper atom fraction', out);
    fprintf('Wrote %s from %d tie-lines.\n', out, numel(diagram.ties));
end
