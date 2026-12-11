function export_scheil_ties()
%EXPORT_SCHEIL_TIES Liquid-solid ties and invariants for Fe-C solidification.
%   Graphite and cementite are both in the hull, so the stable carbon-rich
%   phase is whichever the assessment puts on the lower convex hull. No
%   composition is typed in. Diffusivities use calphad.diffusion where that
%   catalog has the phase; liquid carbon mobility is not in the catalog.

    if exist('OCTAVE_VERSION', 'builtin')
        fprintf('Interpreter: GNU Octave %s\n', OCTAVE_VERSION);
    else
        fprintf('Interpreter: MATLAB %s\n', version);
    end
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    addpath(fullfile(here, 'examples'));
    database = fe_c_assessed();
    phases = {'LIQUID', 'BCC_A2', 'FCC_A1', 'CEMENTITE_D011', 'GRAPHITE'};
    temperatures = 1300:25:1875;
    options = calphad.data_model.solver_options('grid_n', 41);
    invariants = calphad.equilibrium.binary_invariants( ...
        database, 'C', temperatures, phases, options);
    write_invariants(fullfile(here, 'examples', 'fe_c_solidification_invariants.csv'), invariants);
    diagram = calphad.equilibrium.map_binary( ...
        database, 'C', temperatures, phases, options);
    write_ties(fullfile(here, 'examples', 'fe_c_liquid_solid_ties.csv'), database, diagram);
end

function write_invariants(path, invariants)
    fid = fopen(path, 'w');
    fprintf(fid, 'T_K,kind,name,x1,x2,x3,gap_J_mol\n');
    for k = 1:numel(invariants)
        fprintf(fid, '%.4f,%s,%s,%.8g,%.8g,%.8g,%.6g\n', ...
            invariants(k).T, invariants(k).kind, invariants(k).name, ...
            invariants(k).x(1), invariants(k).x(2), invariants(k).x(3), invariants(k).gap);
        fprintf('%s %s at %.2f K, x = %.6g %.6g %.6g\n', ...
            invariants(k).kind, invariants(k).name, invariants(k).T, ...
            invariants(k).x(1), invariants(k).x(2), invariants(k).x(3));
    end
    fclose(fid);
    fprintf('Wrote %s\n', path);
end

function write_ties(path, database, diagram)
    fid = fopen(path, 'w');
    fprintf(fid, ['T_K,phase_left,phase_right,x_left,x_right,' ...
        'G_left,G_right,dG_partitionless,D_solid\n']);
    n_liquid = 0;
    for k = 1:numel(diagram.ties)
        tie = diagram.ties(k);
        liquid_left = strcmp(tie.phase_left, 'LIQUID');
        liquid_right = strcmp(tie.phase_right, 'LIQUID');
        if ~liquid_left && ~liquid_right
            continue
        end
        if liquid_left
            phase_solid = tie.phase_right;
            x_liquid = tie.x_left;
            x_solid = tie.x_right;
        else
            phase_solid = tie.phase_left;
            x_liquid = tie.x_right;
            x_solid = tie.x_left;
        end
        g_liquid = g_of(database, 'LIQUID', x_liquid, tie.T);
        g_solid = g_of(database, phase_solid, x_solid, tie.T);
        g_solid_at_liquid = g_of(database, phase_solid, x_liquid, tie.T);
        if isfinite(g_solid_at_liquid) && isfinite(g_liquid)
            dG = g_solid_at_liquid - g_liquid;
        else
            dG = nan;
        end
        D_solid = diffusivity_of(database, phase_solid, x_solid, tie.T);
        fprintf(fid, '%.2f,%s,%s,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n', ...
            tie.T, tie.phase_left, tie.phase_right, tie.x_left, tie.x_right, ...
            g_liquid, g_solid, dG, D_solid);
        n_liquid = n_liquid + 1;
        fprintf('T=%g  %s / %s  xL=%.5f xS=%.5f  dG=%+.1f  Ds=%.3e\n', ...
            tie.T, 'LIQUID', phase_solid, x_liquid, x_solid, dG, D_solid);
    end
    fclose(fid);
    fprintf('Wrote %s (%d liquid ties)\n', path, n_liquid);
end

function G = g_of(database, phase, x, T)
    G = nan;
    if ~isfinite(x) || x <= 0 || x >= 1
        return
    end
    if strcmp(phase, 'LIQUID')
        point = calphad.equilibrium.constitution_energy(database, 'LIQUID', [x; 1 - x], T);
    elseif strcmp(phase, 'FCC_A1')
        y = x / (1 - x);
        if y <= 0 || y >= 0.49
            return
        end
        point = calphad.equilibrium.constitution_energy(database, 'FCC_A1', {1, [y; 1 - y]}, T);
    elseif strcmp(phase, 'BCC_A2')
        y = x / (3 * (1 - x));
        if y <= 0 || y >= 0.49
            return
        end
        point = calphad.equilibrium.constitution_energy(database, 'BCC_A2', {1, [y; 1 - y]}, T);
    else
        return
    end
    if point.ok
        G = point.G_atom;
    end
end

function D = diffusivity_of(database, phase, x, T)
    D = nan;
    if strcmp(phase, 'FCC_A1')
        y = x / (1 - x);
        D = calphad.diffusion.chemical_diffusivity(database, 'FCC_A1', y, T);
    elseif strcmp(phase, 'BCC_A2')
        y = x / (3 * (1 - x));
        D = calphad.diffusion.chemical_diffusivity(database, 'BCC_A2', y, T);
    end
end
