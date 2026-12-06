function plot_fe_c()
%PLOT_FE_C Fe-C diagram from the lower convex hull, with invariant isotherms.
%   Markers are calculated tie-line ends. Lines join neighboring
%   temperatures of the same phase pair. Temperatures of three-phase
%   equilibria come from binary_invariants. No composition is inserted
%   by hand.

    if exist('OCTAVE_VERSION', 'builtin')
        fprintf('Interpreter: GNU Octave %s\n', OCTAVE_VERSION);
        graphics_toolkit('gnuplot');
    else
        fprintf('Interpreter: MATLAB %s\n', version);
    end

    database = fe_c_assessed();
    phases = {'LIQUID', 'BCC_A2', 'FCC_A1', 'CEMENTITE_D011', 'GRAPHITE', 'HCP_A3'};
    temperatures = 800:25:1900;
    options = calphad.data_model.solver_options('grid_n', 41);
    diagram = calphad.equilibrium.map_binary(database, 'C', temperatures, phases, options);
    invariants = calphad.equilibrium.binary_invariants(database, 'C', temperatures, phases, options);
    report_invariants('Fe-C', invariants);
    if isempty(diagram.ties)
        error('plot:fe_c', 'The Fe-C hull returned no tie-lines, so no boundary was drawn.');
    end
    out = fullfile(fileparts(mfilename('fullpath')), 'examples', 'fe_c_diagram.png');
    plot_binary_diagram(diagram, invariants, 'Fe', 'C', 'carbon atom fraction', out);
    fprintf('Wrote %s from %d tie-lines.\n', out, numel(diagram.ties));
end

function report_invariants(label, invariants)
    if isempty(invariants)
        fprintf('%s invariants: none\n', label);
        return
    end
    for k = 1:numel(invariants)
        fprintf('%s %s at %.2f K, x = %.6g %.6g %.6g, tangent gap %.6g J/mol\n', ...
            label, invariants(k).name, invariants(k).T, ...
            invariants(k).x(1), invariants(k).x(2), invariants(k).x(3), invariants(k).gap);
    end
end
