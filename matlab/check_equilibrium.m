function check_equilibrium()
%CHECK_EQUILIBRIUM Hull, lever rule, and minimizer on hand-entered solutions.
%   The regular-solution and ideal-solution numbers in this file are the
%   mathematical checks. They are not Fe-C or Fe-Cr-Ni parameters.
%   Fe-C is evaluated from fe_c_assessed, whose end-members were read from
%   the open Gohring supplementary file. Fe-Cr-Ni is not mapped: the example
%   has no Cr, Fe, or Ni unary lattice stabilities, and the Fe-Ni pair is
%   not published.

    if exist('OCTAVE_VERSION', 'builtin')
        fprintf('Interpreter: GNU Octave %s\n', OCTAVE_VERSION);
    else
        fprintf('Interpreter: MATLAB %s\n', version);
    end

    check_hull_geometry();
    check_lever();
    check_ideal_binary();
    check_regular_solution();
    check_line_compound();
    check_ideal_multicomponent(3);
    check_ideal_multicomponent(4);
    check_fe_c_constitutions();
    check_binary_invariants();
    check_ag_cu_copper_solubility();
    fprintf('equilibrium checks passed\n');
end

function check_hull_geometry()
    hull = calphad.equilibrium.binary_lower_hull([0, 0.5, 1], [0, 1, 0], {'A', 'A', 'A'});
    require(numel(hull.x) == 2, 'a point above the chord is not a vertex');
    check_close('hull left', hull.x(1), 0);
    check_close('hull right', hull.x(2), 1);
    require(hull.tie(1), 'the chord across a higher point is a tie-line');

    hull = calphad.equilibrium.binary_lower_hull([0, 0.5, 1], [1, 0, 1], {'B', 'B', 'B'});
    require(numel(hull.x) == 3, 'a convex curve keeps every sample');
    require(~any(hull.tie), 'neighboring samples of one convex phase are not a tie-line');

    hull = calphad.equilibrium.binary_lower_hull([0, 1], [0, -1], {'L', 'S'});
    require(numel(hull.x) == 2 && hull.tie(1), 'two phases make one tie-line');
end

function check_lever()
    fractions = calphad.equilibrium.lever_fractions([0.2, 0.8], 0.5);
    check_close('lever left', fractions(1), 0.5);
    check_close('lever right', fractions(2), 0.5);
    require(abs(sum(fractions) - 1) < 1e-12, 'lever fractions sum to 1');
    fractions = calphad.equilibrium.lever_fractions(0.4, 0.4);
    require(numel(fractions) == 1 && fractions(1) == 1, 'one composition is one phase');
end

function check_ideal_binary()
    database = solution_database({'A', 'B'}, 0);
    T = 1000;
    x_b = 0.3;
    result = solve_binary(database, T, x_b, 201);
    require(result.converged, 'ideal binary converges');
    require(numel(result.phases) == 1, 'ideal binary is one phase');
    check_close('ideal mass', result.mass_residual, 0, 1e-8);
    check_close('activity A', result.activities_raoult(1), 1 - x_b, 1e-3);
    check_close('activity B', result.activities_raoult(2), x_b, 1e-3);
end

function check_regular_solution()
    L = 20000;
    database = solution_database({'A', 'B'}, L);
    R = calphad.data_model.R;
    T_c = L / (2 * R);
    hot = solve_binary(database, T_c + 50, 0.3, 201);
    require(hot.converged && numel(hot.phases) == 1, 'above the critical point the solution is one phase');

    T = 1000;
    cold = solve_binary(database, T, 0.5, 201);
    require(cold.converged && numel(cold.phases) == 2, 'inside the miscibility gap there are two phases');
    root = binodal_root(L, R, T);
    xs = sort([cold.phases(1).x(2), cold.phases(2).x(2)]);
    check_close('binodal low', xs(1), root, 0.015);
    check_close('binodal high', xs(2), 1 - root, 0.015);
    check_close('gap mass', cold.mass_residual, 0, 1e-8);
    fprintf('regular solution critical point %.6g K, binodal x=%.6g and %.6g\n', T_c, xs(1), xs(2));
end

function check_line_compound()
    dm = calphad.data_model;
    elements = [ ...
        dm.element_record('A', 1, 0, 0, 'ALPHA')
        dm.element_record('B', 1, 0, 0, 'BETA')];
    species = [ ...
        dm.species_record('A', struct('A', 1))
        dm.species_record('B', struct('B', 1))];
    phases = [ ...
        dm.phase_record('ALPHA', 1, {'A'})
        dm.phase_record('BETA', 1, {'B'})
        dm.phase_record('AB', [1, 1], {{'A'}, {'B'}})];
    zero = dm.piece(200, 3000, [0, 0, 0, 0, 0, 0, 0, 0]);
    formed = dm.piece(200, 3000, [-4000, 0, 0, 0, 0, 0, 0, 0]);
    parameters = [ ...
        dm.parameter_record('G', 'ALPHA', {'A'}, 0, zero, 'check')
        dm.parameter_record('G', 'BETA', {'B'}, 0, zero, 'check')
        dm.parameter_record('G', 'AB', {{'A'}, {'B'}}, 0, formed, 'check')];
    database = dm.database(elements, species, [], phases, parameters);
    conditions = dm.conditions_from_mole_fractions(1000, {'A', 'B'}, [0.75, 0.25]);
    result = calphad.equilibrium.solve(database, conditions, {'ALPHA', 'BETA', 'AB'}, ...
        dm.solver_options('grid_n', 21));
    require(result.converged, 'line compound converges');
    require(numel(result.phases) == 2, 'line compound is a two-phase tie');
    names = sort({result.phases.phase});
    require(strcmp(names{1}, 'AB') && strcmp(names{2}, 'ALPHA'), 'tie is alpha plus the compound');
    amounts = sort([result.phases.atom_fraction]);
    check_close('compound atom fraction', amounts(1), 0.5, 1e-6);
    check_close('alpha atom fraction', amounts(2), 0.5, 1e-6);
    require(result.mass_residual <= dm.solver_options().tol_mass, 'compound mass balance');
end

function check_ideal_multicomponent(components)
    symbols = cell(1, components);
    for k = 1:components
        symbols{k} = char('A' + k - 1);
    end
    database = solution_database(symbols, 0);
    mole = ones(1, components) / components;
    mole(1) = mole(1) + 0.1;
    mole(end) = mole(end) - 0.1;
    conditions = calphad.data_model.conditions_from_mole_fractions(1000, symbols, mole);
    result = calphad.equilibrium.solve(database, conditions, {'LIQUID'}, ...
        calphad.data_model.solver_options('grid_n', 11));
    require(result.converged, sprintf('%d-component ideal solution converges', components));
    require(numel(result.phases) == 1, sprintf('%d-component ideal solution is one phase', components));
    require(result.mass_residual <= 1e-8, sprintf('%d-component mass balance', components));
    target = conditions.N.values(:);
    for k = 1:components
        check_close(sprintf('%d-component activity %s', components, symbols{k}), ...
            result.activities_raoult(k), target(k), 2e-3);
    end
end

function check_fe_c_constitutions()
    database = fe_c_assessed();
    T = 1200;
    liquid = calphad.equilibrium.constitution_energy(database, 'LIQUID', [0.2; 0.8], T);
    bcc = calphad.equilibrium.constitution_energy(database, 'BCC_A2', {[1], [0.02; 0.98]}, T);
    fcc = calphad.equilibrium.constitution_energy(database, 'FCC_A1', {[1], [0.05; 0.95]}, T);
    cementite = calphad.equilibrium.constitution_energy(database, 'CEMENTITE_D011', {[1], [1; 0]}, T);
    graphite = calphad.equilibrium.constitution_energy(database, 'GRAPHITE', 1, T);
    require(liquid.ok && isfinite(liquid.G_atom), 'Fe-C liquid end-members evaluate');
    require(bcc.ok && isfinite(bcc.G_atom), 'Fe-C bcc end-members evaluate');
    require(fcc.ok && isfinite(fcc.G_atom), 'Fe-C fcc end-members evaluate');
    require(cementite.ok && isfinite(cementite.G_atom), 'Fe-C cementite evaluates');
    require(graphite.ok && isfinite(graphite.G_atom), 'Fe-C graphite evaluates');
    check_close('cementite carbon fraction', cementite.x(1), 0.25, 1e-12);

    conditions = calphad.data_model.conditions_from_mole_fractions(1400, {'FE', 'C'}, [0.98, 0.02]);
    result = calphad.equilibrium.solve(database, conditions, ...
        {'LIQUID', 'BCC_A2', 'FCC_A1', 'CEMENTITE_D011', 'GRAPHITE', 'HCP_A3'}, ...
        calphad.data_model.solver_options('grid_n', 41));
    require(result.converged, 'Fe-C equilibrium converges');
    require(result.mass_residual <= 1e-8, 'Fe-C mass balance');
    for k = 1:numel(result.phases)
        fprintf('Fe-C 1400 K, x_C=0.02: %s atom fraction %.6g\n', ...
            result.phases(k).phase, result.phases(k).atom_fraction);
    end

    diagram = calphad.equilibrium.map_binary(database, 'C', [1200, 1500, 1700], ...
        {'LIQUID', 'BCC_A2', 'FCC_A1', 'CEMENTITE_D011', 'GRAPHITE', 'HCP_A3'}, ...
        calphad.data_model.solver_options('grid_n', 31));
    require(~isempty(diagram.ties), 'Fe-C hull produces tie-lines at the sampled temperatures');
    for k = 1:numel(diagram.ties)
        require(diagram.ties(k).x_left >= -1e-8 && diagram.ties(k).x_right <= 1 + 1e-8, ...
            'Fe-C tie-line compositions stay inside the binary');
    end
    fprintf('Fe-Cr-Ni section was not calculated: unary lattice stabilities for Cr, Fe, and Ni are not in the example, and the Fe-Ni interaction is unpublished.\n');
end

function result = solve_binary(database, T, x_b, grid_n)
    conditions = calphad.data_model.conditions_from_mole_fractions(T, {'A', 'B'}, [1 - x_b, x_b]);
    result = calphad.equilibrium.solve(database, conditions, {'LIQUID'}, ...
        calphad.data_model.solver_options('grid_n', grid_n));
end

function database = solution_database(symbols, L)
    dm = calphad.data_model;
    elements = dm.element_record(symbols{1}, 1, 0, 0, 'LIQUID');
    species = dm.species_record(symbols{1}, struct(symbols{1}, 1));
    for k = 2:numel(symbols)
        elements = [elements, dm.element_record(symbols{k}, 1, 0, 0, 'LIQUID')]; %#ok<AGROW>
        species = [species, dm.species_record(symbols{k}, struct(symbols{k}, 1))]; %#ok<AGROW>
    end
    phase = dm.phase_record('LIQUID', 1, symbols);
    zero = dm.piece(200, 5000, [0, 0, 0, 0, 0, 0, 0, 0]);
    parameters = dm.parameter_record('G', 'LIQUID', symbols(1), 0, zero, 'check');
    for k = 2:numel(symbols)
        parameters = [parameters, dm.parameter_record('G', 'LIQUID', symbols(k), 0, zero, 'check')]; %#ok<AGROW>
    end
    if L ~= 0 && numel(symbols) == 2
        parameters = [parameters, calphad.mixing.L_parameter('LIQUID', symbols, 0, L, 'check', 200, 5000)];
    end
    database = dm.database(elements, species, [], phase, parameters);
end

function check_binary_invariants()
    R = calphad.data_model.R;
    T_eutectic = 10000 / (10 + R * log(2));
    found = calphad.equilibrium.binary_invariants( ...
        ideal_eutectic_database(), 'B', 400:25:900, {'SOLID_A', 'SOLID_B', 'LIQUID'}, ...
        calphad.data_model.solver_options('grid_n', 41));
    require(numel(found) == 1, 'ideal liquid has one three-phase isotherm');
    require(strcmp(found.kind, 'eutectic'), 'ideal liquid isotherm is a eutectic');
    require(strcmp(found.name, 'eutectic SOLID_A + LIQUID + SOLID_B'), 'eutectic name lists the three phases');
    check_close('ideal eutectic T', found.T, T_eutectic, 1);
    check_close('ideal eutectic x_B left', found.x(1), 0, 1e-6);
    check_close('ideal eutectic x_B mid', found.x(2), 0.5, 0.02);
    check_close('ideal eutectic x_B right', found.x(3), 1, 1e-6);
    fprintf('ideal eutectic %.6g K (analytic %.6g K)\n', found.T, T_eutectic);

    found = calphad.equilibrium.binary_invariants( ...
        compound_database('GAMMA', [10000, -16, 0, 0, 0, 0, 0, 0]), 'B', 400:25:900, ...
        {'ALPHA', 'BETA', 'GAMMA'}, calphad.data_model.solver_options('grid_n', 5));
    require(numel(found) == 1 && strcmp(found.kind, 'eutectoid'), 'compound above the chord on heating is a eutectoid');
    require(strcmp(found.name, 'eutectoid ALPHA + BETA + GAMMA'), 'eutectoid name lists the three phases');
    check_close('eutectoid T', found.T, 625, 1);
    check_close('eutectoid x', found.x(2), 0.5, 1e-6);

    found = calphad.equilibrium.binary_invariants( ...
        compound_database('LIQUID', [-10000, 16, 0, 0, 0, 0, 0, 0]), 'B', 400:25:900, ...
        {'ALPHA', 'BETA', 'LIQUID'}, calphad.data_model.solver_options('grid_n', 5));
    require(numel(found) == 1 && strcmp(found.kind, 'peritectic'), 'middle solid stable on cooling with liquid is a peritectic');
    require(strcmp(found.name, 'peritectic ALPHA + BETA + LIQUID'), 'peritectic name lists the three phases');
    check_close('peritectic T', found.T, 625, 1);

    found = calphad.equilibrium.binary_invariants( ...
        compound_database('GAMMA', [-10000, 16, 0, 0, 0, 0, 0, 0]), 'B', 400:25:900, ...
        {'ALPHA', 'BETA', 'GAMMA'}, calphad.data_model.solver_options('grid_n', 5));
    require(numel(found) == 1 && strcmp(found.kind, 'peritectoid'), 'middle solid stable on cooling is a peritectoid');
    require(strcmp(found.name, 'peritectoid ALPHA + BETA + GAMMA'), 'peritectoid name lists the three phases');
    check_close('peritectoid T', found.T, 625, 1);
end

function check_ag_cu_copper_solubility()
    % (Ag,Cu)(Va) is substitutional. The copper-rich solvus below the
    % eutectic and the solidus above it are the same common tangent.
    database = ag_cu_assessed();
    options = calphad.data_model.solver_options('grid_n', 41);
    diagram = calphad.equilibrium.map_binary(database, 'CU', 1030:5:1080, ...
        {'LIQUID', 'FCC_A1'}, options);
    solvus_T = -inf;
    solvus = [NaN, NaN];
    solidus_T = inf;
    solidus_x = NaN;
    for k = 1:numel(diagram.ties)
        tie = diagram.ties(k);
        both_fcc = strcmp(tie.phase_left, 'FCC_A1') && strcmp(tie.phase_right, 'FCC_A1');
        if both_fcc && tie.T >= solvus_T
            solvus_T = tie.T;
            solvus = [tie.x_left, tie.x_right];
        end
        copper_solidus = strcmp(tie.phase_left, 'LIQUID') && strcmp(tie.phase_right, 'FCC_A1') && tie.x_right > 0.5;
        if copper_solidus && tie.T <= solidus_T
            solidus_T = tie.T;
            solidus_x = tie.x_right;
        end
    end
    require(all(isfinite(solvus)) && isfinite(solidus_x), ...
        'copper-rich fcc meets the liquid on both sides of the eutectic');
    check_close('copper solubility through the eutectic', solidus_x, solvus(2), 0.01);
    dx = 1e-4;
    left = fcc_slope(database, solvus(1), solvus_T, dx);
    right = fcc_slope(database, solvus(2), solvus_T, dx);
    check_close('fcc gap slope', left.slope, right.slope, 5);
    gap = right.G - (left.G + left.slope * (solvus(2) - solvus(1)));
    check_close('fcc gap tangent', gap, 0, 5);
    fprintf('Ag-Cu copper solubility %.6g at %.0f K and %.6g at %.0f K\n', ...
        solvus(2), solvus_T, solidus_x, solidus_T);
end

function side = fcc_slope(database, x, T, dx)
    side.G = fcc_energy(database, x, T);
    side.slope = (fcc_energy(database, x + dx, T) - fcc_energy(database, x - dx, T)) / (2 * dx);
end

function G = fcc_energy(database, x, T)
    point = calphad.equilibrium.constitution_energy(database, 'FCC_A1', {[1 - x; x], 1}, T);
    G = point.G_atom;
end

function database = ideal_eutectic_database()
    dm = calphad.data_model;
    elements = [ ...
        dm.element_record('A', 1, 0, 0, 'SOLID_A')
        dm.element_record('B', 1, 0, 0, 'SOLID_B')];
    species = [ ...
        dm.species_record('A', struct('A', 1))
        dm.species_record('B', struct('B', 1))];
    phases = [ ...
        dm.phase_record('SOLID_A', 1, {'A'})
        dm.phase_record('SOLID_B', 1, {'B'})
        dm.phase_record('LIQUID', 1, {'A', 'B'})];
    zero = dm.piece(200, 2000, [0, 0, 0, 0, 0, 0, 0, 0]);
    melt = dm.piece(200, 2000, [10000, -10, 0, 0, 0, 0, 0, 0]);
    parameters = [ ...
        dm.parameter_record('G', 'SOLID_A', {'A'}, 0, zero, 'check')
        dm.parameter_record('G', 'SOLID_B', {'B'}, 0, zero, 'check')
        dm.parameter_record('G', 'LIQUID', {'A'}, 0, melt, 'check')
        dm.parameter_record('G', 'LIQUID', {'B'}, 0, melt, 'check')];
    database = dm.database(elements, species, [], phases, parameters);
end

function database = compound_database(right_name, beta_coeff)
    dm = calphad.data_model;
    elements = [ ...
        dm.element_record('A', 1, 0, 0, 'ALPHA')
        dm.element_record('B', 1, 0, 0, right_name)];
    species = [ ...
        dm.species_record('A', struct('A', 1))
        dm.species_record('B', struct('B', 1))];
    phases = [ ...
        dm.phase_record('ALPHA', 1, {'A'})
        dm.phase_record('BETA', [1, 1], {{'A'}, {'B'}})
        dm.phase_record(right_name, 1, {'B'})];
    span = dm.piece(200, 2000, [0, 0, 0, 0, 0, 0, 0, 0]);
    formed = dm.piece(200, 2000, beta_coeff);
    parameters = [ ...
        dm.parameter_record('G', 'ALPHA', {'A'}, 0, span, 'check')
        dm.parameter_record('G', 'BETA', {{'A'}, {'B'}}, 0, formed, 'check')
        dm.parameter_record('G', right_name, {'B'}, 0, span, 'check')];
    database = dm.database(elements, species, [], phases, parameters);
end

function root = binodal_root(L, R, T)
    lo = 1e-6;
    hi = 0.5;
    for k = 1:60
        mid = 0.5 * (lo + hi);
        if log(mid / (1 - mid)) + (L / (R * T)) * (1 - 2 * mid) > 0
            hi = mid;
        else
            lo = mid;
        end
    end
    root = 0.5 * (lo + hi);
end

function require(condition, message)
    if ~condition
        error('check:equilibrium', '%s', message);
    end
end

function check_close(label, actual, expected, tol)
    if nargin < 4
        tol = 1e-8;
    end
    if ~isfinite(actual) || abs(actual - expected) > tol
        error('check:equilibrium', '%s: got %.10g, expected %.10g', label, actual, expected);
    end
end
