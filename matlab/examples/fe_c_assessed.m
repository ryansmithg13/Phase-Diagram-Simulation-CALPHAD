function database = fe_c_assessed()
%FE_C_ASSESSED Fe-C interaction file plus the end-members needed for equilibrium.
%   The interaction, cementite, and bcc magnetic parameters are
%   fe_c_interactions. The added lines are the Fe-C (not Fe-N) Gibbs
%   energies printed in the same open supplementary TDB:
%   H. Goehring, O. Fabrichnaya, A. Leineweber, and E. J. Mittemeijer,
%   Metall. Mater. Trans. A 47 (2016) 6173-6186,
%   DOI 10.1007/s11661-016-3731-0.
%   Reference tags are the tags printed on those lines. The file's own
%   reference list expands 85Gui, 86Gus, 82Her, and 88And. Nitrogen
%   parameters are not copied.

    database = fe_c_interactions();
    dm = calphad.data_model;
    Tlo = 298.15;
    Thi = 6000;
    functions = [ ...
        dm.function_record('GHSERCC', {dm.piece(Tlo, Thi, ghsercc(dm))})
        dm.function_record('GFCCFE', { ...
            dm.piece(Tlo, 1811, add_fn(dm, poly(dm, [-1462.4, 8.282, -1.15, 6.4e-4]), 'GHSERFE'))
            dm.piece(1811, Thi, add_fn(dm, add_pow(dm, poly(dm, [-1713.815, 0.940009]), -9, 4.9251e30), 'GHSERFE'))
            })
        dm.function_record('GLIQFE', { ...
            dm.piece(Tlo, 1811, add_fn(dm, add_pow(dm, poly(dm, [12040.17, -6.55843]), 7, -3.67516e-21), 'GHSERFE'))
            dm.piece(1811, Thi, poly(dm, [-10838.83, 291.302, -46]))
            })
        dm.function_record('GHCPFE', { ...
            dm.piece(Tlo, 1811, add_fn(dm, poly(dm, [-3705.78, 12.591, -1.15, 6.4e-4]), 'GHSERFE'))
            dm.piece(1811, Thi, add_fn(dm, add_pow(dm, poly(dm, [-3957.195, 5.249009]), -9, 4.9251e30), 'GHSERFE'))
            })
        ];
    database.functions = [database.functions(:).', functions(:).'];
    extra = { ...
        gpar(dm, 'GRAPHITE', {'C'}, dm.expr_function('GHSERCC'), '86Gus')
        gpar(dm, 'LIQUID', {'C'}, add_fn(dm, poly(dm, [117369, -24.63]), 'GHSERCC'), '86Gus')
        gpar(dm, 'LIQUID', {'FE'}, dm.expr_function('GLIQFE'), '85Gui')
        gpar(dm, 'BCC_A2', {{'FE'}, {'VA'}}, dm.expr_function('GHSERFE'), '79Agr')
        gpar(dm, 'BCC_A2', {{'FE'}, {'C'}}, ...
            add_fn(dm, add_fn(dm, poly(dm, [322050, 75.667]), 'GHSERFE', 1), 'GHSERCC', 3), '85Gus')
        gpar(dm, 'FCC_A1', {{'FE'}, {'VA'}}, dm.expr_function('GFCCFE'), '79Agr')
        gpar(dm, 'FCC_A1', {{'FE'}, {'C'}}, ...
            add_fn(dm, add_fn(dm, poly(dm, [77207, -15.877]), 'GFCCFE'), 'GHSERCC'), '85Gus')
        gpar(dm, 'HCP_A3', {{'FE'}, {'VA'}}, dm.expr_function('GHCPFE'), '85Gui')
        gpar(dm, 'HCP_A3', {{'FE'}, {'C'}}, ...
            add_fn(dm, add_fn(dm, poly(dm, [52905, -11.9075]), 'GFCCFE'), 'GHSERCC', 0.5), '88And')
        mag(dm, 'TC', 'FCC_A1', {{'FE'}, {'VA'}}, -201, '82Her')
        mag(dm, 'BMAGN', 'FCC_A1', {{'FE'}, {'VA'}}, -2.1, '82Her')
        mag(dm, 'TC', 'FCC_A1', {{'FE'}, {'C'}}, -201, '85Gus')
        mag(dm, 'BMAGN', 'FCC_A1', {{'FE'}, {'C'}}, -2.1, '85Gus')
        };
    for k = 1:numel(extra)
        database.parameters(end + 1) = extra{k};
    end
end

function parameter = gpar(dm, phase_name, constituents, expr, ref)
    parameter = dm.parameter_record('G', phase_name, constituents, 0, ...
        dm.piece(298.15, 6000, expr), ref);
end

function parameter = mag(dm, kind, phase_name, constituents, value, ref)
    parameter = dm.parameter_record(kind, phase_name, constituents, 0, ...
        dm.piece(298.15, 6000, [value, 0, 0, 0, 0, 0, 0, 0]), ref);
end

function expr = ghsercc(dm)
    expr = poly(dm, [-17368.441, 170.73, -24.3, -4.723e-4]);
    expr = dm.expr_add(expr, dm.expr_div(dm.expr_number(2562600), dm.expr_T()));
    expr = add_pow(dm, expr, -2, -2.643e8);
    expr = add_pow(dm, expr, -3, 1.2e10);
end

function expr = poly(dm, coeff)
    expr = dm.expr_number(coeff(1));
    T = dm.expr_T();
    if numel(coeff) >= 2
        expr = dm.expr_add(expr, dm.expr_mul(dm.expr_number(coeff(2)), T));
    end
    if numel(coeff) >= 3
        expr = dm.expr_add(expr, dm.expr_mul(dm.expr_number(coeff(3)), dm.expr_mul(T, dm.expr_ln_T())));
    end
    if numel(coeff) >= 4
        expr = dm.expr_add(expr, dm.expr_mul(dm.expr_number(coeff(4)), dm.expr_mul(T, T)));
    end
end

function expr = add_fn(dm, expr, name, factor)
    if nargin < 4
        factor = 1;
    end
    term = dm.expr_function(name);
    if factor ~= 1
        term = dm.expr_mul(dm.expr_number(factor), term);
    end
    expr = dm.expr_add(expr, term);
end

function expr = add_pow(dm, expr, power, factor)
    term = dm.expr_number(1);
    count = abs(power);
    for k = 1:count
        term = dm.expr_mul(term, dm.expr_T());
    end
    if power < 0
        term = dm.expr_div(dm.expr_number(factor), term);
    else
        term = dm.expr_mul(dm.expr_number(factor), term);
    end
    expr = dm.expr_add(expr, term);
end
