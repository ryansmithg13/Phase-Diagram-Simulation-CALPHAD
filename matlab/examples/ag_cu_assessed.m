function database = ag_cu_assessed()
%AG_CU_ASSESSED Ag-Cu liquid and fcc parameters read from the NIST solder TDB.
%   The file is the open solder-alloy database compiled by Ursula R.
%   Kattner, NIST, last update 04-Aug-2017:
%   https://www.metallurgy.nist.gov/phase/solder/NIST-solder.tdb
%   Unary Gibbs energies are the GHSERAG, GHSERCU, G(LIQUID,AG), and
%   G(LIQUID,CU) lines tagged 91Din in that file (A. T. Dinsdale, CALPHAD
%   15 (1991) 317-425). Fcc end-members are GHSERAG and GHSERCU, tagged 0.
%   The four Ag-Cu interaction lines are tagged 86Hay (F. H. Hayes,
%   H. L. Lukas, G. Effenberg, and G. Petzow, Z. Metallkd. 77 (1986)
%   749-754). No coefficient was taken from the journal text. The TDB
%   prints a blank upper limit on the interaction lines; 3000 K is the
%   last temperature of GHSERAG in the same file. Cu functions in that
%   file continue to 3200 K, and those pieces keep that limit. Ag-Cu-Pb
%   and Ag-Cu-Sn terms are not part of this binary.

    dm = calphad.data_model;
    elements = [ ...
        dm.element_record('AG', 107.87, 5744.6, 42.551, 'FCC_A1')
        dm.element_record('CU', 63.546, 5004.1, 33.150, 'FCC_A1')];
    species = [ ...
        dm.species_record('AG', struct('AG', 1))
        dm.species_record('CU', struct('CU', 1))
        dm.species_record('VA')];
    functions = [ ...
        dm.function_record('GHSERAG', { ...
            dm.piece(298.15, 1234.93, [-7209.512, 118.202013, -23.8463314, -0.001790585, -3.98587e-07, -12011, 0, 0])
            dm.piece(1234.93, 3000, [-15095.252, 190.266404, -33.472, 0, 0, 0, 0, 1.412e29])
            })
        dm.function_record('GHSERCU', { ...
            dm.piece(298.15, 1357.77, [-7770.458, 130.485235, -24.112392, -0.00265684, 1.29223e-07, 52478, 0, 0])
            dm.piece(1357.77, 3200, [-13542.026, 183.803828, -31.38, 0, 0, 0, 0, 3.642e29])
            })];
    phases = [ ...
        dm.phase_record('LIQUID', 1, {'AG', 'CU'})
        dm.phase_record('FCC_A1', [1, 1], {{'AG', 'CU'}, {'VA'}})];
    parameters = [ ...
        dm.parameter_record('G', 'LIQUID', {'AG'}, 0, { ...
            dm.piece(298.15, 1235.08, liquid_piece(dm, [11025.076, -8.891021], 7, -1.034e-20, 'GHSERAG'))
            dm.piece(1235.08, 3000, liquid_piece(dm, [11508.141, -9.301747], -9, -1.412e29, 'GHSERAG'))
            }, '91Din')
        dm.parameter_record('G', 'LIQUID', {'CU'}, 0, { ...
            dm.piece(298.15, 1358.02, liquid_piece(dm, [12964.736, -9.511904], 7, -5.849e-21, 'GHSERCU'))
            dm.piece(1358.02, 3200, liquid_piece(dm, [13495.481, -9.922344], -9, -3.642e29, 'GHSERCU'))
            }, '91Din')
        dm.parameter_record('G', 'FCC_A1', {{'AG'}, {'VA'}}, 0, ...
            dm.piece(298.15, 3000, dm.expr_function('GHSERAG')), '91Din')
        dm.parameter_record('G', 'FCC_A1', {{'CU'}, {'VA'}}, 0, ...
            dm.piece(298.15, 3200, dm.expr_function('GHSERCU')), '91Din')
        calphad.mixing.L_parameter('LIQUID', {'AG', 'CU'}, 0, [17323.40, -4.46819], '86Hay', 298.15, 3000)
        calphad.mixing.L_parameter('LIQUID', {'AG', 'CU'}, 1, [1654.38, -2.35285], '86Hay', 298.15, 3000)
        calphad.mixing.L_parameter('FCC_A1', {{'AG', 'CU'}, {'VA'}}, 0, [36061.88, -10.44288], '86Hay', 298.15, 3000)
        calphad.mixing.L_parameter('FCC_A1', {{'AG', 'CU'}, {'VA'}}, 1, -4310.12, '86Hay', 298.15, 3000)];
    database = dm.database(elements, species, functions, phases, parameters);
end

function expr = liquid_piece(dm, linear, power, factor, ghser_name)
    expr = dm.expr_number(linear(1));
    expr = dm.expr_add(expr, dm.expr_mul(dm.expr_number(linear(2)), dm.expr_T()));
    expr = add_pow(dm, expr, power, factor);
    expr = dm.expr_add(expr, dm.expr_function(ghser_name));
end

function expr = add_pow(dm, expr, power, factor)
    term = dm.expr_number(1);
    for k = 1:abs(power)
        term = dm.expr_mul(term, dm.expr_T());
    end
    if power < 0
        term = dm.expr_div(dm.expr_number(factor), term);
    else
        term = dm.expr_mul(dm.expr_number(factor), term);
    end
    expr = dm.expr_add(expr, term);
end
