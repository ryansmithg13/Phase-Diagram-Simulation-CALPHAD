function check_unary_piece()
%CHECK_UNARY_PIECE Check a piecewise GHSER polynomial and its derivatives.
%   In Matlab, from the repository root:
%       addpath('matlab'); check_unary_piece
%   The polynomial is the SGTE basis
%   a + b*T + c*T*ln(T) + d*T^2 + e*T^3 + f/T + g*T^7 + h*T^(-9).
%   A shared breakpoint belongs to the piece that starts there.
%   Expected values are computed in this file and are not calls into
%   calphad.gibbs.

    addpath(fileparts(mfilename('fullpath')));
    check_records();
    check_coefficient_pieces();
    check_expression_pieces();
    check_database_energies();
    fprintf('check_unary_piece passed\n');
end

function check_records()
    dm = calphad.data_model;
    require(dm.R == 8.314462618, 'R');
    require(dm.P_BAR == 101325, 'P_BAR');
    require(dm.T_SER == 298.15, 'T_SER');

    options = dm.solver_options();
    require(options.grid_n == 201, 'grid_n');
    require(options.tol_mass == 1e-8, 'tol_mass');
    require(options.tol_mu == 1e-3, 'tol_mu');
    require(options.tol_y == 1e-10, 'tol_y');
    require(options.max_iter == 50, 'max_iter');
    options = dm.solver_options('grid_n', 21);
    require(options.grid_n == 21 && options.max_iter == 50, 'grid_n override');
    require_error('calphad:InvalidRecord', @() dm.solver_options('not_an_option', 1));

    fractions = dm.conditions_from_mole_fractions(1000, {'A', 'B'}, [1, 3]);
    require(abs(dm.map_value(fractions.N, 'A') - 0.25) < 1e-15, 'mole fraction A');
    require(abs(dm.map_value(fractions.N, 'B') - 0.75) < 1e-15, 'mole fraction B');
    require(abs(sum(fractions.N.values) - 1) < 1e-15, 'mole fractions sum to 1');
    require(fractions.P == dm.P_BAR && fractions.T == 1000, 'default pressure');

    amounts = dm.conditions(1000, struct('A', 2, 'B', 5));
    require(dm.map_value(amounts.N, 'A') == 2 && dm.map_value(amounts.N, 'B') == 5, ...
        'absolute amounts');

    vacancy = dm.species_record('VA');
    require(isempty(vacancy.element_counts.symbols), 'vacancy stoichiometry');

    result = dm.equilibrium_result();
    for name = {'T', 'P', 'converged', 'phases', 'chemical_potentials', ...
            'activities_ser', 'activities_raoult', 'total_G', 'mass_residual'}
        require(isfield(result, name{1}), ['equilibrium field ' name{1}]);
    end
    phase = dm.equilibrium_phase('FCC', 1, 1, struct('A', 1), -10);
    filled = dm.equilibrium_result(700, dm.P_BAR, true, phase, struct('A', -10), ...
        struct('A', 1), struct('A', 1), -10, 0);
    require(filled.converged && filled.phases{1}.G_m == -10, 'equilibrium phase');

    entry = dm.constitution_entry('AB', {1, 1}, 0.25);
    state = dm.constitution(entry);
    require(strcmp(state.phases{1}.name, 'AB') && state.phases{1}.amount == 0.25, ...
        'constitution');
    require(numel(state.phases{1}.y) == 2, 'constitution sublattices');

    diagram = dm.diagram();
    require(isfield(diagram.boundaries, 'phase_right'), 'boundary segment');
    require(isfield(diagram.tie_lines, 'x_left'), 'tie line');
    require(isfield(diagram.invariants, 'T'), 'invariant');
    require(isfield(diagram.region_labels, 'label'), 'region label');
end

function check_coefficient_pieces()
    % Two GHSER-style pieces. Every power in the SGTE basis is nonzero.
    coeff1 = [1200, -20, 4, 1.5e-3, -2e-7, 800, 1e-16, 1e24];
    coeff2 = [-500, 10, -1.5, 2e-3, 1e-6, -300, -1e-18, 5e23];
    pieces = {calphad.data_model.piece(298.15, 700, coeff1), ...
        calphad.data_model.piece(700, 2000, coeff2)};

    check_piece(pieces, 500, coeff1, 'interior of the first piece');
    check_piece(pieces, 298.15, coeff1, 'lower endpoint');
    check_piece(pieces, 1200, coeff2, 'interior of the second piece');
    check_piece(pieces, 2000, coeff2, 'upper endpoint');
    check_piece(pieces, 700, coeff2, 'shared breakpoint');
    require(abs(reference_G(coeff1, 700) - reference_G(coeff2, 700)) > 1, ...
        'the two pieces differ at the breakpoint');
    [boundary, ok] = calphad.gibbs.eval_pieces(pieces, 700);
    require(ok, 'breakpoint evaluation');
    require(abs(boundary - reference_G(coeff1, 700)) > 1, ...
        'breakpoint uses the piece that starts there');

    check_finite_difference(coeff1, 500);
    check_finite_difference(coeff2, 1200);
    check_outside(pieces, 250);
    check_outside(pieces, 2001);

    % A gap: the upper end of a piece is included when no later piece starts there.
    gap = {calphad.data_model.piece(300, 400, [1, 0, 0, 0, 0, 0, 0, 0]), ...
        calphad.data_model.piece(500, 600, [2, 0, 0, 0, 0, 0, 0, 0])};
    check_piece(gap, 300, [1, 0, 0, 0, 0, 0, 0, 0], 'gap lower endpoint');
    check_piece(gap, 400, [1, 0, 0, 0, 0, 0, 0, 0], 'upper end before a gap');
    check_outside(gap, 450);
    check_piece(gap, 500, [2, 0, 0, 0, 0, 0, 0, 0], 'piece after a gap');
    check_piece(gap, 600, [2, 0, 0, 0, 0, 0, 0, 0], 'gap upper endpoint');
end

function check_expression_pieces()
    % The same a + b*T + c*T*ln(T) polynomial written as an expression tree.
    first = linear_ln(100, -5, 2);
    second = linear_ln(-50, 1, 0.5);
    pieces = {calphad.data_model.piece(298.15, 600, first), ...
        calphad.data_model.piece(600, 1500, second)};
    check_piece(pieces, 400, [100, -5, 2, 0, 0, 0, 0, 0], 'expression interior');
    check_piece(pieces, 600, [-50, 1, 0.5, 0, 0, 0, 0, 0], 'expression breakpoint');
    check_piece(pieces, 1500, [-50, 1, 0.5, 0, 0, 0, 0, 0], 'expression upper end');
    check_outside(pieces, 200);
end

function check_database_energies()
    dm = calphad.data_model;
    coeff_a1 = [1200, -20, 4, 1.5e-3, -2e-7, 800, 1e-16, 1e24];
    coeff_a2 = [-500, 10, -1.5, 2e-3, 1e-6, -300, -1e-18, 5e23];
    coeff_b = [800, -15, 2, 1e-3, 0, 100, 0, 0];
    pieces_a = {dm.piece(298.15, 700, coeff_a1), dm.piece(700, 2000, coeff_a2)};

    stability = dm.expr_add(dm.expr_function('GHSERA'), dm.expr_add( ...
        dm.expr_number(600), dm.expr_mul(dm.expr_number(0.2), dm.expr_T())));
    formation = dm.expr_add(dm.expr_number(5000), dm.expr_add( ...
        dm.expr_mul(dm.expr_number(-10), dm.expr_T()), ...
        dm.expr_mul(dm.expr_number(0.5), dm.expr_mul(dm.expr_T(), dm.expr_ln_T()))));
    compound = dm.expr_add( ...
        dm.expr_mul(dm.expr_number(2), dm.expr_function('GHSERA')), ...
        dm.expr_add(dm.expr_function('GHSERB'), formation));

    db = dm.database( ...
        [dm.element_record('A', 1, 0, 0, 'FCC'), dm.element_record('B', 2, 0, 0, 'BCC')], ...
        [dm.species_record('A', struct('A', 1)), dm.species_record('B', struct('B', 1)), ...
            dm.species_record('VA')], ...
        [dm.function_record('GHSERA', pieces_a, {}), ...
            dm.function_record('GHSERB', dm.piece(298.15, 2000, coeff_b), {}), ...
            dm.function_record('GHCPA', dm.piece(298.15, 2000, stability), {'GHSERA'})], ...
        [dm.phase_record('FCC', 1, {'A'}), dm.phase_record('HCP', 1, {'A'}), ...
            dm.phase_record('BCC', 1, {'B'}), dm.phase_record('AB', [2, 1], {{'A'}, {'B'}}), ...
            dm.phase_record('LIQUID', 1, {'A', 'B'})], ...
        [dm.parameter_record('G', 'FCC', {'A'}, 0, ...
            dm.piece(298.15, 2000, dm.expr_function('GHSERA')), ''), ...
            dm.parameter_record('G', 'HCP', {'A'}, 0, ...
            dm.piece(298.15, 2000, dm.expr_function('GHCPA')), ''), ...
            dm.parameter_record('G', 'BCC', {'B'}, 0, ...
            dm.piece(298.15, 2000, dm.expr_function('GHSERB')), ''), ...
            dm.parameter_record('G', 'AB', {{'A'}, {'B'}}, 0, ...
            dm.piece(298.15, 2000, compound), '')]);

    temperatures = [298.15, 500, 700, 1200, 2000];
    coeffs = {coeff_a1, coeff_a1, coeff_a2, coeff_a2, coeff_a2};
    for k = 1:numel(temperatures)
        T = temperatures(k);
        coeff = coeffs{k};
        [value, ok] = calphad.gibbs.ghser(db, 'A', T);
        require(ok, 'ghser in range');
        check_close(sprintf('GHSERA T=%g', T), value, reference_G(coeff, T));
        [value, ok] = calphad.gibbs.ghser_dT(db, 'A', T);
        require(ok, 'ghser dT');
        check_close(sprintf('GHSERA dT T=%g', T), value, reference_dT(coeff, T));
        [value, ok] = calphad.gibbs.ghser_dT2(db, 'A', T);
        require(ok, 'ghser dT2');
        check_close(sprintf('GHSERA dT2 T=%g', T), value, reference_dT2(coeff, T));

        [value, ok] = calphad.gibbs.lattice_stability(db, 'A', 'FCC', T);
        require(ok && value == 0, 'stable lattice stability is 0');
        [value, ok] = calphad.gibbs.lattice_stability_dT(db, 'A', 'FCC', T);
        require(ok && value == 0, 'stable lattice stability dT is 0');
        [value, ok] = calphad.gibbs.lattice_stability_dT2(db, 'A', 'FCC', T);
        require(ok && value == 0, 'stable lattice stability dT2 is 0');

        [value, ok] = calphad.gibbs.lattice_stability(db, 'A', 'HCP', T);
        require(ok, 'metastable lattice stability');
        check_close(sprintf('HCP stability T=%g', T), value, 600 + 0.2 * T);
        [value, ok] = calphad.gibbs.lattice_stability_dT(db, 'A', 'HCP', T);
        require(ok, 'metastable lattice stability dT');
        check_close(sprintf('HCP stability dT T=%g', T), value, 0.2);
        [value, ok] = calphad.gibbs.lattice_stability_dT2(db, 'A', 'HCP', T);
        require(ok, 'metastable lattice stability dT2');
        check_close(sprintf('HCP stability dT2 T=%g', T), value, 0);

        [value, ok] = calphad.gibbs.endmember_G(db, 'HCP', 'A', T);
        require(ok, 'HCP end-member');
        check_close(sprintf('HCP G T=%g', T), value, reference_G(coeff, T) + 600 + 0.2 * T);
        [value, ok] = calphad.gibbs.endmember_G_dT(db, 'HCP', 'A', T);
        require(ok, 'HCP end-member dT');
        check_close(sprintf('HCP dT T=%g', T), value, reference_dT(coeff, T) + 0.2);

        [G, d1, d2] = compound_reference(T, coeff, coeff_b);
        [value, ok] = calphad.gibbs.endmember_G(db, 'AB', {{'A'}, {'B'}}, T);
        require(ok, 'compound end-member');
        check_close(sprintf('AB G T=%g', T), value, G);
        [value, ok] = calphad.gibbs.endmember_G_dT(db, 'AB', {{'A'}, {'B'}}, T);
        require(ok, 'compound dT');
        check_close(sprintf('AB dT T=%g', T), value, d1);
        [value, ok] = calphad.gibbs.endmember_G_dT2(db, 'AB', {{'A'}, {'B'}}, T);
        require(ok, 'compound dT2');
        check_close(sprintf('AB dT2 T=%g', T), value, d2);
        fprintf('AB T=%g K  G=%.10g J/mol  dG/dT=%.10g  d2G/dT2=%.10g\n', T, G, d1, d2);
    end

    [value, ok] = calphad.gibbs.ghser(db, 'A', 250);
    require(~ok && isnan(value), 'GHSER below the table');
    require(calphad.gibbs.composition_derivative(db, 'FCC', 'A') == 0, ...
        'unary composition derivative');
    require(calphad.gibbs.composition_derivative(db, 'AB', {{'A'}, {'B'}}) == 0, ...
        'stoichiometric composition derivative');
    require_error('calphad:NotStoichiometric', ...
        @() calphad.gibbs.composition_derivative(db, 'LIQUID', {'A'}));
    require_error('calphad:NotUnary', ...
        @() calphad.gibbs.lattice_stability(db, 'A', 'AB', 500));
end

function check_piece(pieces, T, coeff, label)
    [value, ok] = calphad.gibbs.eval_pieces(pieces, T);
    require(ok, [label ' value']);
    check_close([label ' G'], value, reference_G(coeff, T));
    [d1, ok] = calphad.gibbs.eval_pieces_dT(pieces, T);
    require(ok, [label ' dT']);
    check_close([label ' dG/dT'], d1, reference_dT(coeff, T));
    [d2, ok] = calphad.gibbs.eval_pieces_dT2(pieces, T);
    require(ok, [label ' dT2']);
    check_close([label ' d2G/dT2'], d2, reference_dT2(coeff, T));
    fprintf('T=%g K  G=%.10g J/mol  dG/dT=%.10g  d2G/dT2=%.10g  (%s)\n', ...
        T, value, d1, d2, label);
end

function check_outside(pieces, T)
    [value, ok] = calphad.gibbs.eval_pieces(pieces, T);
    require(~ok && isnan(value), sprintf('T=%g is outside every piece', T));
    [value, ok] = calphad.gibbs.eval_pieces_dT(pieces, T);
    require(~ok && isnan(value), sprintf('dG/dT at T=%g is outside every piece', T));
    [value, ok] = calphad.gibbs.eval_pieces_dT2(pieces, T);
    require(~ok && isnan(value), sprintf('d2G/dT2 at T=%g is outside every piece', T));
end

function check_finite_difference(coeff, T)
    % Interior only. A breakpoint can be discontinuous, so a step across it
    % is not the derivative of the selected piece.
    h = 1e-3;
    gp = reference_G(coeff, T + h);
    gm = reference_G(coeff, T - h);
    g0 = reference_G(coeff, T);
    fd1 = (gp - gm) / (2 * h);
    fd2 = (gp - 2 * g0 + gm) / h^2;
    require(abs(fd1 - reference_dT(coeff, T)) < 1e-4, 'finite-difference dG/dT');
    require(abs(fd2 - reference_dT2(coeff, T)) < 1e-3, 'finite-difference d2G/dT2');
end

function value = reference_G(coeff, T)
    a = coeff(1); b = coeff(2); c = coeff(3); d = coeff(4);
    e = coeff(5); f = coeff(6); g = coeff(7); h = coeff(8);
    value = a + b * T + c * T * log(T) + d * T^2 + e * T^3 + f / T + g * T^7 + h * T^(-9);
end

function value = reference_dT(coeff, T)
    b = coeff(2); c = coeff(3); d = coeff(4);
    e = coeff(5); f = coeff(6); g = coeff(7); h = coeff(8);
    value = b + c * log(T) + c + 2 * d * T + 3 * e * T^2 - f / T^2 + 7 * g * T^6 - 9 * h * T^(-10);
end

function value = reference_dT2(coeff, T)
    c = coeff(3); d = coeff(4); e = coeff(5);
    f = coeff(6); g = coeff(7); h = coeff(8);
    value = c / T + 2 * d + 6 * e * T + 2 * f / T^3 + 42 * g * T^5 + 90 * h * T^(-11);
end

function [G, d1, d2] = compound_reference(T, coeff_a, coeff_b)
    % Per mole of formula units: 2*GHSERA + GHSERB + 5000 - 10*T + 0.5*T*ln(T).
    G = 2 * reference_G(coeff_a, T) + reference_G(coeff_b, T) + 5000 - 10 * T + 0.5 * T * log(T);
    d1 = 2 * reference_dT(coeff_a, T) + reference_dT(coeff_b, T) - 10 + 0.5 * log(T) + 0.5;
    d2 = 2 * reference_dT2(coeff_a, T) + reference_dT2(coeff_b, T) + 0.5 / T;
end

function expr = linear_ln(a, b, c)
    dm = calphad.data_model;
    expr = dm.expr_add(dm.expr_number(a), dm.expr_add( ...
        dm.expr_mul(dm.expr_number(b), dm.expr_T()), ...
        dm.expr_mul(dm.expr_number(c), dm.expr_mul(dm.expr_T(), dm.expr_ln_T()))));
end

function check_close(label, got, expected)
    tol = 1e-8 * max(1, abs(expected));
    if ~isfinite(got) || abs(got - expected) > tol
        error('check_unary_piece:Mismatch', '%s: got %.16g, expected %.16g.', ...
            label, got, expected);
    end
end

function require(cond, message)
    if ~cond
        error('check_unary_piece:Mismatch', '%s', message);
    end
end

function require_error(identifier, thunk)
    threw = false;
    try
        thunk();
    catch err
        threw = strcmp(err.identifier, identifier);
    end
    if ~threw
        error('check_unary_piece:Mismatch', 'Expected error %s.', identifier);
    end
end
