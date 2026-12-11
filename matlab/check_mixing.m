function check_mixing()
%CHECK_MIXING Ideal mixing, Redlich-Kister excess, and cited Fe-C / Fe-Cr-Ni points.
%   From the repository root, in Matlab or Octave:
%       addpath('matlab'); addpath('matlab/examples'); check_mixing
%   Expected energies below are expanded from the definitions in this file.
%   They are not calls into calphad.mixing. Published coefficients are the
%   ones stored by fe_c_interactions and fe_cr_ni_interactions.

    root = fileparts(mfilename('fullpath'));
    addpath(root);
    addpath(fullfile(root, 'examples'));
    check_ideal();
    check_binary_series();
    check_ternary_product();
    check_enthalpy_polynomial();
    check_curvature();
    check_fe_c();
    check_fe_c_cited();
    check_fe_cr_ni();
    check_fe_cr_ni_cited();
    check_reference_partials();
    check_rejections();
    fprintf('check_mixing passed\n');
end

function check_ideal()
    T = 1000;
    R = calphad.data_model.R;
    y = [0.25; 0.75];
    out = calphad.mixing.ideal_mixing(y, 1, T);
    require(out.ok && out.H == 0, 'ideal enthalpy is zero');
    expected = R * T * (y(1) * log(y(1)) + y(2) * log(y(2)));
    check_close('ideal G', out.G, expected);
    check_close('ideal dG/dy1', out.dG_dy(1), R * T * (log(y(1)) + 1));
    check_close('ideal dG/dy2', out.dG_dy(2), R * T * (log(y(2)) + 1));

    pure = calphad.mixing.ideal_mixing([1, 0], 1, T);
    require(pure.ok && pure.G == 0, 'pure ideal energy is 0');
    floor_y = calphad.mixing.LN_FLOOR;
    check_close('pure partner derivative', pure.dG_dy(2), R * T * (log(floor_y) + 1));
    check_close('pure self derivative', pure.dG_dy(1), R * T);

    scaled = calphad.mixing.ideal_mixing({[1], [0.2; 0.8]}, [1, 3], T);
    expected_scaled = 3 * R * T * (0.2 * log(0.2) + 0.8 * log(0.8));
    check_close('site-ratio ideal', scaled.G, expected_scaled);
    cold = calphad.mixing.ideal_mixing(y, 1, 0);
    require(~cold.ok && isnan(cold.G), 'nonpositive T is not a result');
end

function check_binary_series()
    T = 1000;
    x = 0.25;
    regular = calphad.mixing.binary_mixing(x, T, 10000);
    require(regular.ok && ~regular.enthalpy_known, 'value L has no enthalpy');
    check_close('regular excess', regular.G_excess, 1875);
    check_close('regular dGex/dx', regular.dG_dx_excess, 5000);
    check_close('regular partial first', regular.dG_dy_excess(1), 2500);
    check_close('regular partial second', regular.dG_dy_excess(2), 7500);
    R = calphad.data_model.R;
    check_close('ideal dG/dx', regular.dG_dx_ideal, R * T * log(0.25 / 0.75));

    subregular = calphad.mixing.binary_mixing(x, T, [10000, 500]);
    check_close('subregular excess', subregular.G_excess, 1921.875);
    as_polynomial = calphad.mixing.binary_mixing(x, T, [10000, 500], true);
    check_close('a+bT excess', as_polynomial.G_excess, 95625);
    check_close('a+bT enthalpy', as_polynomial.H_excess, 1875);

    [g, d1, d2] = hand_series(0.75, 0.25, [10000, 500], [0, 0]);
    check_close('hand subregular', subregular.G_excess, g);
    check_close('hand partial 1', subregular.dG_dy_excess(1), d1);
    check_close('hand partial 2', subregular.dG_dy_excess(2), d2);

    pure = calphad.mixing.binary_mixing(0, T, [10000, -20]);
    require(pure.G_ideal == 0 && pure.G_excess == 0, 'binary endpoint mixing is 0');
    other = calphad.mixing.binary_mixing(1, T, 10000);
    require(other.G_mix == 0, 'other binary endpoint mixing is 0');

    sample = calphad.mixing.binary_mixing(0.4, 1200, [2000, -500, 80]);
    fd = finite_difference(@(z) energy_at(z, 1200, [2000, -500, 80]), 0.4, 1e-6);
    check_fd('binary dG/dx', sample.dG_dx, fd);
end

function value = energy_at(x, T, L)
    out = calphad.mixing.binary_mixing(x, T, L);
    value = out.G_mix;
end

function check_ternary_product()
    y = [0.2; 0.3; 0.1];
    symmetric = calphad.mixing.ternary_interaction(y, 100);
    check_close('symmetric product', symmetric.G, 0.6);
    check_close('symmetric d1', symmetric.dG_dy(1), 3);
    check_close('symmetric d2', symmetric.dG_dy(2), 2);
    check_close('symmetric d3', symmetric.dG_dy(3), 6);
    stored_zero = calphad.mixing.ternary_interaction(y, [100, 0, 0]);
    check_close('stored higher zeros', stored_zero.G, 0.2);

    on_simplex = [0.2; 0.5; 0.3];
    weighted = calphad.mixing.ternary_interaction(on_simplex, [100, 200, 400]);
    check_close('simplex Muggianu', weighted.G, 7.2);

    wide = calphad.mixing.ternary_mixing(on_simplex, 1500, ...
        {[1000, -200], [0], [400]}, [9000]);
    expect = hand_pair(0.2, 0.5, [1000, -200]) + hand_pair(0.2, 0.3, 0) + ...
        hand_pair(0.5, 0.3, 400) + 0.2 * 0.5 * 0.3 * 9000;
    check_close('ternary assembly', wide.G_excess, expect);
    fd = finite_difference(@(z) ternary_energy(z, 1500), on_simplex, 1e-6);
    for k = 1:3
        check_fd(sprintf('ternary partial %d', k), wide.dG_dy(k), fd(k));
    end
end

function value = ternary_energy(x, T)
    out = calphad.mixing.ternary_mixing(x, T, {[1000, -200], [0], [400]}, [9000]);
    value = out.G_mix;
end

function check_enthalpy_polynomial()
    % L = 1000 - 2T + 0.5 T ln T. Then L - T dL/dT = 1000 - 0.5 T.
    coeff = [1000, -2, 0.5, 0, 0, 0, 0, 0];
    T = 1000;
    out = calphad.mixing.binary_mixing(0.7, T, coeff, true);
    require(out.enthalpy_known, 'coefficient enthalpy');
    check_close('T ln T enthalpy', out.H_excess, 105);
    L = 1000 - 2 * T + 0.5 * T * log(T);
    check_close('T ln T excess', out.G_excess, 0.21 * L);
end

function check_curvature()
    R = calphad.data_model.R;
    T = 1000;
    critical = calphad.mixing.binary_mixing(0.5, T, 2 * R * T);
    check_close('critical slope', critical.dG_dx, 0);
    d2_critical = curvature(T, 2 * R * T);
    require(abs(d2_critical) < 1e-3, 'critical curvature');
    d2 = curvature(T, 10000);
    check_close('regular curvature', d2, 4 * R * T - 20000);
end

function d2 = curvature(T, L)
    h = 1e-5;
    right = calphad.mixing.binary_mixing(0.5 + h, T, L);
    left = calphad.mixing.binary_mixing(0.5 - h, T, L);
    d2 = (right.dG_dx - left.dG_dx) / (2 * h);
end

function check_fe_c()
    database = fe_c_interactions();
    require(numel(database.parameters) == 17, 'Fe-C parameter count');
    T = 1800;
    x_c = 0.2;
    x_fe = 0.8;
    L0 = -124320 + 28.5 * T;
    L1 = 19300;
    L2 = 49260 - 19 * T;
    require(abs(L0 - (-73020)) < 1e-9 && abs(L2 - 15060) < 1e-9, 'Fe-C liquid L');
    difference = x_c - x_fe;
    series = L0 + L1 * difference + L2 * difference^2;
    enthalpy_series = -124320 + 19300 * difference + 49260 * difference^2;
    expect_g = x_c * x_fe * series;
    expect_h = x_c * x_fe * enthalpy_series;
    check_close('Fe-C liquid literal', expect_g, -12668.544);
    check_close('Fe-C liquid enthalpy literal', expect_h, -18906.624);

    stored = calphad.data_model.find_parameter(database, 'L', 'LIQUID', {'C', 'FE'}, 0);
    [stored_L, ok] = calphad.gibbs.eval_pieces(stored.pieces, T);
    require(ok, 'Fe-C liquid piece');
    check_close('stored L0', stored_L, L0);

    excess = calphad.mixing.excess_G(database, 'LIQUID', [x_c, x_fe], T);
    direct = calphad.mixing.binary_mixing(x_fe, T, [L0, L1, L2]);
    require(excess.ok && excess.enthalpy_known, 'Fe-C liquid excess');
    check_close('Fe-C liquid G', excess.G, expect_g);
    check_close('Fe-C liquid H', excess.H, expect_h);
    check_close('Fe-C liquid matches binary_mixing', excess.G, direct.G_excess);

    mixed = calphad.mixing.dG_dy(database, 'LIQUID', [x_c; x_fe], T);
    require(mixed.ok && ~mixed.reference_ok, 'liquid has no end-member reference');
    fd = finite_difference(@(y) mix_at(database, 'LIQUID', y, T), {[x_c; x_fe]}, 1e-6);
    check_fd('Fe-C dG/dy_C', mixed.dG_dy{1}(1), fd(1));
    check_fd('Fe-C dG/dy_FE', mixed.dG_dy{1}(2), fd(2));

    bcc_y = {1, [0.1; 0.9]};
    bcc = calphad.mixing.excess_G(database, 'BCC_A2', bcc_y, 1000);
    require(bcc.ok, 'Fe-C bcc');
    check_close('Fe-C bcc G', bcc.G, -17100);
    check_close('Fe-C bcc H', bcc.H, 0);
    check_close('Fe-C bcc dC', bcc.dG_dy{2}(1), -171000);
    check_close('Fe-C bcc dVA', bcc.dG_dy{2}(2), -19000);
    check_close('Fe-C bcc dFE', bcc.dG_dy{1}(1), -17100);

    fcc_y = {1, [0.2; 0.8]};
    fcc = calphad.mixing.excess_G(database, 'FCC_A1', fcc_y, 1200);
    check_close('Fe-C fcc G', fcc.G, -5547.36);
    check_close('Fe-C fcc H', fcc.H, -5547.36);
    check_close('Fe-C fcc dC', fcc.dG_dy{2}(1), -27736.8);

    hcp_y = {1, [0.2; 0.8]};
    hcp = calphad.mixing.excess_G(database, 'HCP_A3', hcp_y, 800);
    check_close('Fe-C hcp G', hcp.G, -4768.864);
    check_close('Fe-C hcp H', hcp.H, -4768.864);

    cold = calphad.mixing.excess_G(database, 'LIQUID', [x_c, x_fe], 200);
    hot = calphad.mixing.excess_G(database, 'LIQUID', [x_c, x_fe], 6000.1);
    require(~cold.ok && ~hot.ok && isnan(cold.G) && isnan(hot.G), 'Fe-C range');
    edge = calphad.mixing.excess_G(database, 'LIQUID', [x_c, x_fe], 298.15);
    require(edge.ok, 'Fe-C lower endpoint is included');
end

function check_fe_cr_ni()
    database = fe_cr_ni_interactions();
    require(numel(database.parameters) == 33, 'Fe-Cr-Ni parameter count');
    require_missing(database, 'BCC_A2', {{'FE', 'NI'}, {'VA'}});
    require_missing(database, 'FCC_A1', {{'FE', 'NI'}, {'VA'}});
    require_missing(database, 'HCP_A3', {{'CR', 'NI'}, {'VA'}});
    require_missing(database, 'HCP_A3', {{'CR', 'FE', 'NI'}, {'VA'}});

    T = 1000;
    y_bcc = {[0.3; 0.7; 0], 1};
    bcc = calphad.mixing.excess_G(database, 'BCC_A2', y_bcc, T);
    require(bcc.ok, 'Cr-Fe bcc edge');
    check_close('Cr-Fe bcc G', bcc.G, 2272.2);
    check_close('Cr-Fe bcc H', bcc.H, 4305);
    fd = finite_difference(@(y) excess_at(database, 'BCC_A2', y, T), y_bcc, 1e-6);
    for s = 1:2
        for i = 1:numel(y_bcc{s})
            check_fd(sprintf('bcc partial %d,%d', s, i), bcc.dG_dy{s}(i), fd{s}(i));
        end
    end

    T_liquid = 1873;
    x = [0.2; 0.5; 0.3];
    pairs = { ...
        [ab_value([-17737, 7.996546], T_liquid), ab_value(-1331, T_liquid)], ...
        ab_value([318, -7.3318; 16941, -6.3696], T_liquid), ...
        ab_value([-16911, 5.1622; 10180, -4.146656], T_liquid)};
    ternary_L = [ ...
        ab_value([130000, -50], T_liquid), ...
        ab_value([80000, -50], T_liquid), ...
        ab_value([60000, -50], T_liquid)];
    expect = hand_pair(x(1), x(2), pairs{1}) + hand_pair(x(1), x(3), pairs{2}) + ...
        hand_pair(x(2), x(3), pairs{3}) + hand_muggianu(x, ternary_L);
    liquid = calphad.mixing.excess_G(database, 'LIQUID', x, T_liquid);
    model = calphad.mixing.ternary_mixing(x, T_liquid, pairs, ternary_L);
    require(liquid.ok, 'Fe-Cr-Ni liquid');
    check_close('Fe-Cr-Ni liquid G', liquid.G, expect);
    check_close('Fe-Cr-Ni liquid matches ternary_mixing', liquid.G, model.G_excess);
    enthalpy_L = [-17737, -1331, 318, 16941, -16911, 10180, 130000, 80000, 60000];
    expect_h = hand_pair(x(1), x(2), enthalpy_L(1:2)) + ...
        hand_pair(x(1), x(3), enthalpy_L(3:4)) + ...
        hand_pair(x(2), x(3), enthalpy_L(5:6)) + ...
        hand_muggianu(x, enthalpy_L(7:9));
    check_close('Fe-Cr-Ni liquid H', liquid.H, expect_h);
    fd = finite_difference(@(y) mix_at(database, 'LIQUID', y, T_liquid), {x}, 1e-6);
    mixed = calphad.mixing.dG_dy(database, 'LIQUID', x, T_liquid);
    for i = 1:3
        check_fd(sprintf('liquid partial %d', i), mixed.dG_dy{1}(i), fd(i));
    end

    below = calphad.mixing.excess_G(database, 'LIQUID', x, 299);
    require(~below.ok, 'Fe-Cr-Ni range starts at 300 K');
end

function check_fe_c_cited()
    database = fe_c_interactions();
    T = 1000;
    cementite = [-10195.860754, 690.949887637, -118.47637, -0.0007, 0, 590527, 0, 0];
    [stored, ok] = calphad.gibbs.endmember_G(database, 'CEMENTITE_D011', {{'FE'}, {'C'}}, T);
    require(ok, 'cementite FE:C');
    check_close('cementite FE:C', stored, sgte_value(cementite, T));

    ghser = sgte_value([1225.7, 124.134, -23.5143, -0.00439752, -5.8927e-8, 77359, 0, 0], T);
    [va, va_ok] = calphad.gibbs.endmember_G(database, 'CEMENTITE_D011', {{'FE'}, {'VA'}}, T);
    require(va_ok, 'cementite FE:VA');
    check_close('cementite FE:VA', va, 3 * ghser + 44782 - 11.59 * T);
    ghser_high = sgte_value([-25383.581, 299.31255, -46, 0, 0, 0, 0, 2.29603e31], 2000);
    [va_high, high_ok] = calphad.gibbs.endmember_G(database, 'CEMENTITE_D011', {{'FE'}, {'VA'}}, 2000);
    require(high_ok, 'cementite FE:VA above 1811 K');
    check_close('cementite FE:VA high', va_high, 3 * ghser_high + 44782 - 11.59 * 2000);

    vacant = calphad.mixing.excess_G(database, 'CEMENTITE_D011', {1, [0.2; 0.8]}, T);
    require(vacant.ok && vacant.G == 0 && vacant.H == 0, 'cementite has no excess L');
    missing_L = false;
    try
        calphad.data_model.find_parameter(database, 'L', 'CEMENTITE_D011', {{'FE'}, {'C', 'VA'}}, 0);
    catch err
        missing_L = strcmp(err.identifier, 'calphad:NotFound');
    end
    require(missing_L, 'no cementite L was entered');

    pure = calphad.magnetic.bcc_gibbs(database, 'BCC_A2', {1, [0; 1]}, 500);
    require(pure.ok && pure.Tc_raw == 1043 && pure.beta_raw == 2.22, 'Fe bcc magnetic end-member');
    check_ihj('pure Fe 500 K', pure, 500, 1043, 2.22);
    hot = calphad.magnetic.bcc_gibbs(database, 'BCC_A2', {1, [0; 1]}, 1500);
    check_ihj('pure Fe 1500 K', hot, 1500, 1043, 2.22);
    shared = calphad.magnetic.bcc_gibbs(database, 'BCC_A2', {1, [0.5; 0.5]}, 500);
    require(shared.ok && shared.Tc_raw == 1043 && shared.beta_raw == 2.22, ...
        'Fe:C and Fe:VA magnetic end-members are both 1043 and 2.22');
    cold = calphad.magnetic.bcc_gibbs(database, 'BCC_A2', {1, [0; 1]}, 200);
    require(~cold.ok && isnan(cold.G), 'bcc magnetic pieces start at 298.15 K');

    cementite = calphad.magnetic.cementite_gibbs( ...
        database, 'CEMENTITE_D011', {1, [1; 0]}, 400);
    require(cementite.ok && cementite.p == 0.28 && cementite.afm_factor == -3, ...
        'cementite uses p = 0.28 and AFM factor -3');
    require(cementite.Tc_raw == 485 && cementite.beta_raw == 1.008, 'cementite FE:C magnetic');
    check_ihj_p('cementite 400 K', cementite, 400, 485, 1.008, 0.28);
    vacant_mag = calphad.magnetic.cementite_gibbs( ...
        database, 'CEMENTITE_D011', {1, [0; 1]}, 400);
    require(vacant_mag.ok && vacant_mag.Tc_raw == 485 && vacant_mag.beta_raw == 1.51, ...
        'cementite FE:VA magnetic');
    bcc_same = calphad.magnetic.ihj_bcc(400, 485, 1.51);
    require(abs(cementite.G - bcc_same.G) > 1, ...
        'cementite p = 0.28 is not the BCC p = 0.4 value');
end

function check_fe_cr_ni_cited()
    database = fe_cr_ni_interactions();
    T = 1000;
    [cr_cr, ok_cr] = calphad.gibbs.endmember_G(database, 'SIGMA', {{'FE'}, {'CR'}, {'CR'}}, T);
    [cr_fe, ok_fe] = calphad.gibbs.endmember_G(database, 'SIGMA', {{'FE'}, {'CR'}, {'FE'}}, T);
    [ni_cr, ok_ni] = calphad.gibbs.endmember_G(database, 'SIGMA', {{'NI'}, {'CR'}, {'CR'}}, T);
    require(ok_cr && ok_fe && ok_ni, 'sigma formation terms');
    check_close('sigma FE:CR:CR', cr_cr, 92300 - 95.96 * T);
    check_close('sigma FE:CR:FE', cr_fe, 117300 - 95.96 * T);
    check_close('sigma NI:CR:CR', ni_cr, 180000 - 170 * T);
    missing_hillert = false;
    try
        calphad.data_model.find_parameter(database, 'G', 'SIGMA', {{'FE'}, {'CR'}, {'NI'}}, 0);
    catch err
        missing_hillert = strcmp(err.identifier, 'calphad:NotFound');
    end
    require(missing_hillert, 'Hillert sigma excess was not entered');

    y_cr = 0.3;
    y_fe = 0.7;
    Tc = y_cr * (-311.5) + y_fe * 1043 + y_cr * y_fe * (1650 + 550 * (y_cr - y_fe));
    beta = y_cr * 0.008 + y_fe * 2.22 + y_cr * y_fe * (-0.85);
    require(abs(Tc - 936.95) < 1e-9 && abs(beta - 1.3779) < 1e-12, 'Cr-Fe magnetic literals');
    out = calphad.magnetic.bcc_gibbs(database, 'BCC_A2', {[y_cr; y_fe; 0], 1}, 800);
    require(out.ok, 'Cr-Fe magnetic sum');
    check_close('Cr-Fe Tc', out.Tc_raw, Tc);
    check_close('Cr-Fe beta', out.beta_raw, beta);
    check_ihj('Cr-Fe 800 K', out, 800, Tc, beta);

    flipped = calphad.magnetic.ihj_bcc(800, -Tc, -beta);
    direct = calphad.magnetic.ihj_bcc(800, Tc, beta);
    check_close('AFM factor -1', flipped.G, direct.G);

    pure_cr = calphad.magnetic.bcc_gibbs(database, 'BCC_A2', {[1; 0; 0], 1}, 400);
    require(pure_cr.ok && pure_cr.Tc_raw == -311.5 && pure_cr.beta_raw == 0.008, ...
        'Cr Neel temperature and moment from Dinsdale');
    require(abs(pure_cr.Tc - 311.5) < 1e-12 && abs(pure_cr.beta - 0.008) < 1e-15, ...
        'AFM factor -1 recovers TN = 311.5');
    check_ihj('pure Cr 400 K', pure_cr, 400, 311.5, 0.008);
end

function check_ihj_p(label, out, T, Tc, beta, p)
    [g, dg] = hand_g_p(T / Tc, p, T / Tc <= 1);
    R = calphad.data_model.R;
    ln_term = log(beta + 1);
    check_close([label ' G'], out.G, R * T * ln_term * g);
    check_close([label ' dG/dT'], out.dGdT, R * ln_term * (g + (T / Tc) * dg));
    A = 518 / 1125 + (11692 / 15975) * (1 / p - 1);
    if p == 0.28
        check_close('Dinsdale D for p = 0.28', A, 2.342456517);
    end
end

function [g, dg_dtau] = hand_g_p(tau, p, below)
    A = 518 / 1125 + (11692 / 15975) * (1 / p - 1);
    scale = 1 / A;
    if below
        short_range = (474 / 497) * (1 / p - 1);
        series = 79 / (140 * p * tau) + short_range * (tau^3 / 6 + tau^9 / 135 + tau^15 / 600);
        g = 1 - scale * series;
        dseries = -79 / (140 * p * tau^2) + short_range * (tau^2 / 2 + tau^8 / 15 + tau^14 / 40);
        dg_dtau = -scale * dseries;
    else
        series = tau^(-5) / 10 + tau^(-15) / 315 + tau^(-25) / 1500;
        g = -scale * series;
        dseries = -0.5 * tau^(-6) - (1 / 21) * tau^(-16) - (1 / 60) * tau^(-26);
        dg_dtau = -scale * dseries;
    end
end

function check_ihj(label, out, T, Tc, beta)
    [g_low, dg_low] = hand_g(1);
    [g_high, ~] = hand_g_above(1);
    require(abs(g_low - g_high) < 1e-12, 'g(tau) is continuous at Tc');
    published = 1 - (0.905299383 + 0.153008346 + 0.00680037095 + 0.00153008346);
    check_close('published g(1)', g_low, published);
    [g, dg] = hand_g(T / Tc);
    if T / Tc > 1
        [g, dg] = hand_g_above(T / Tc);
    end
    R = calphad.data_model.R;
    ln_term = log(beta + 1);
    check_close([label ' G'], out.G, R * T * ln_term * g);
    check_close([label ' dG/dT'], out.dGdT, R * ln_term * (g + (T / Tc) * dg));
    fd = (ihj_G(T + 1e-4, Tc, beta) - ihj_G(T - 1e-4, Tc, beta)) / 2e-4;
    check_fd([label ' dG/dT difference'], out.dGdT, fd);
    require(abs(dg_low) > 0, 'below-Tc slope is used');
end

function value = ihj_G(T, Tc, beta)
    point = calphad.magnetic.ihj_bcc(T, Tc, beta);
    value = point.G;
end

function value = sgte_value(coeff, T)
    value = coeff(1) + coeff(2) * T + coeff(3) * T * log(T) + coeff(4) * T^2 + ...
        coeff(5) * T^3 + coeff(6) / T + coeff(7) * T^7 + coeff(8) * T^(-9);
end

function [g, dg_dtau] = hand_g(tau)
    p = 0.4;
    A = 518 / 1125 + (11692 / 15975) * (1 / p - 1);
    scale = 1 / A;
    short_range = (474 / 497) * (1 / p - 1);
    series = 79 / (140 * p * tau) + short_range * (tau^3 / 6 + tau^9 / 135 + tau^15 / 600);
    g = 1 - scale * series;
    dseries = -79 / (140 * p * tau^2) + short_range * (tau^2 / 2 + tau^8 / 15 + tau^14 / 40);
    dg_dtau = -scale * dseries;
end

function [g, dg_dtau] = hand_g_above(tau)
    p = 0.4;
    A = 518 / 1125 + (11692 / 15975) * (1 / p - 1);
    scale = 1 / A;
    series = tau^(-5) / 10 + tau^(-15) / 315 + tau^(-25) / 1500;
    g = -scale * series;
    dseries = -0.5 * tau^(-6) - (1 / 21) * tau^(-16) - (1 / 60) * tau^(-26);
    dg_dtau = -scale * dseries;
end

function check_reference_partials()
    dm = calphad.data_model;
    elements = [ ...
        dm.element_record('A', 1, 0, 0, 'LIQUID')
        dm.element_record('B', 1, 0, 0, 'LIQUID')];
    species = [ ...
        dm.species_record('A', struct('A', 1))
        dm.species_record('B', struct('B', 1))];
    phase = dm.phase_record('LIQUID', 1, {'A', 'B'});
    pieces_a = dm.piece(200, 2000, [1000, 0, 0, 0, 0, 0, 0, 0]);
    pieces_b = dm.piece(200, 2000, [2500, 0, 0, 0, 0, 0, 0, 0]);
    parameters = { ...
        dm.parameter_record('G', 'LIQUID', {'A'}, 0, pieces_a, 'check')
        dm.parameter_record('G', 'LIQUID', {'B'}, 0, pieces_b, 'check')
        calphad.mixing.L_parameter('LIQUID', {'A', 'B'}, 0, 4000, 'check', 200, 2000)};
    database = dm.database(elements, species, [], phase, parameters);
    y = [0.2; 0.8];
    out = calphad.mixing.dG_dy(database, 'LIQUID', y, 500);
    require(out.ok && out.reference_ok, 'reference included');
    check_close('reference G', out.G_reference, 2200);
    check_close('reference dA', out.dG_reference{1}(1), 1000);
    check_close('reference dB', out.dG_reference{1}(2), 2500);
    check_close('reference excess', out.G_excess, 640);
    check_close('total mixes reference', out.G_mix, out.G_reference + out.G_ideal + out.G_excess);
end

function check_rejections()
    dm = calphad.data_model;
    elements = [ ...
        dm.element_record('A', 1, 0, 0, 'ALPHA')
        dm.element_record('B', 1, 0, 0, 'ALPHA')];
    species = [ ...
        dm.species_record('A', struct('A', 1))
        dm.species_record('B', struct('B', 1))];
    phase = dm.phase_record('ALPHA', [1, 1], {{'A', 'B'}, {'A', 'B'}});
    parameter = calphad.mixing.L_parameter('ALPHA', {{'A', 'B'}, {'A', 'B'}}, 0, 1000, ...
        'check', 200, 2000);
    database = dm.database(elements, species, [], phase, {parameter});
    y = {[0.4; 0.6], [0.3; 0.7]};
    require_error('calphad:NotSubstitutional', ...
        @() calphad.mixing.excess_G(database, 'ALPHA', y, 1000));
    require_error('calphad:InvalidSiteFraction', ...
        @() calphad.mixing.binary_mixing(1.2, 1000, 10));
    require_error('calphad:InvalidTemperature', ...
        @() calphad.mixing.ideal_mixing([0.5, 0.5], 1, [1000, 1100]));
end

function value = mix_at(database, phase_name, y, T)
    out = calphad.mixing.dG_dy(database, phase_name, y, T);
    value = out.G_mix;
end

function value = excess_at(database, phase_name, y, T)
    out = calphad.mixing.excess_G(database, phase_name, y, T);
    value = out.G;
end

function values = ab_value(rows, T)
    if isvector(rows)
        rows = double(rows(:).');
        values = rows(1);
        if numel(rows) > 1
            values = values + rows(2) * T;
        end
        return
    end
    values = zeros(1, size(rows, 1));
    for k = 1:size(rows, 1)
        values(k) = rows(k, 1) + rows(k, 2) * T;
    end
end

function [G, dGi, dGj] = hand_series(yi, yj, a, b)
    if nargin < 4
        b = zeros(size(a));
    end
    L = a + b;
    G = 0;
    dGi = 0;
    dGj = 0;
    difference = yi - yj;
    for v = 0:numel(L) - 1
        power = 1;
        dpower = 0;
        for k = 1:v
            power = power * difference;
        end
        if v == 1
            dpower = 1;
        elseif v > 1
            dpower = v;
            for k = 1:(v - 1)
                dpower = dpower * difference;
            end
        end
        series = L(v + 1) * power;
        dseries = L(v + 1) * dpower;
        G = G + yi * yj * series;
        dGi = dGi + yj * series + yi * yj * dseries;
        dGj = dGj + yi * series - yi * yj * dseries;
    end
end

function G = hand_pair(yi, yj, L)
    [G, ~, ~] = hand_series(yi, yj, L, zeros(size(L)));
end

function G = hand_muggianu(y, L)
    total = y(1) + y(2) + y(3);
    product = y(1) * y(2) * y(3);
    G = 0;
    for v = 0:2
        corrected = y(v + 1) + (1 - total) / 3;
        G = G + product * corrected * L(v + 1);
    end
end

function fd = finite_difference(thunk, y, h)
    if iscell(y)
        fd = cell(size(y));
        for s = 1:numel(y)
            fd{s} = zeros(numel(y{s}), 1);
            for i = 1:numel(y{s})
                fd{s}(i) = difference_at(thunk, y, s, i, h);
            end
        end
        if numel(y) == 1
            fd = fd{1};
        end
        return
    end
    column = y(:);
    fd = zeros(numel(column), 1);
    for i = 1:numel(column)
        fd(i) = difference_at(thunk, column, 0, i, h);
    end
end

function slope = difference_at(thunk, y, sub, index, h)
    if sub == 0
        current = y(index);
    else
        current = y{sub}(index);
    end
    if current - h < 0
        forward = shift_fraction(y, sub, index, h);
        further = shift_fraction(y, sub, index, 2 * h);
        slope = (-3 * thunk(y) + 4 * thunk(forward) - thunk(further)) / (2 * h);
        return
    end
    forward = shift_fraction(y, sub, index, h);
    backward = shift_fraction(y, sub, index, -h);
    slope = (thunk(forward) - thunk(backward)) / (2 * h);
end

function shifted = shift_fraction(y, sub, index, step)
    shifted = y;
    if sub == 0
        shifted(index) = shifted(index) + step;
    else
        shifted{sub}(index) = shifted{sub}(index) + step;
    end
end

function require_missing(database, phase_name, constituents)
    missing = true;
    try
        calphad.data_model.find_parameter(database, 'L', phase_name, constituents, 0);
        missing = false;
    catch err
        missing = strcmp(err.identifier, 'calphad:NotFound');
    end
    if ~missing
        error('check_mixing:Mismatch', 'Unexpected L parameter on %s.', phase_name);
    end
end

function check_close(label, got, expected)
    tol = 1e-8 * max(1, abs(expected));
    if ~isfinite(got) || abs(got - expected) > tol
        error('check_mixing:Mismatch', '%s: got %.16g, expected %.16g.', label, got, expected);
    end
end

function check_fd(label, got, expected)
    tol = 1e-4 * max(1, abs(expected));
    if ~isfinite(got) || ~isfinite(expected) || abs(got - expected) > tol
        error('check_mixing:Mismatch', '%s: got %.16g, finite difference %.16g.', ...
            label, got, expected);
    end
end

function require(cond, message)
    if ~cond
        error('check_mixing:Mismatch', '%s', message);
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
        error('check_mixing:Mismatch', 'Expected error %s.', identifier);
    end
end
