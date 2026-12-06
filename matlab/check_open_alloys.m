function check_open_alloys()
%CHECK_OPEN_ALLOYS Load the open-alloy databases and check cited excess values.
%   From the repository root, in Matlab or Octave:
%       addpath('matlab'); addpath('matlab/examples'); check_open_alloys
%   The expected energies are expanded from the polynomials printed in the
%   example files. They are not a second call into the same expression.

    root = fileparts(mfilename('fullpath'));
    addpath(root);
    addpath(fullfile(root, 'examples'));

    ti = ti_al_v_interactions();
    solder = solder_interactions();
    hea = hea_interactions();
    brass = cu_sn_zn_interactions();
    alzn = al_zn_interactions();

    check_records(ti, 'Ti-Al-V', 101);
    check_records(solder, 'solder', 79);
    check_records(hea, 'HEA', 154);
    check_records(brass, 'Cu-Sn-Zn', 7);
    check_records(alzn, 'Al-Zn', 6);

    check_ti_liquid(ti);
    check_solder_liquid(solder);
    check_hea_liquid(hea);
    check_brass(brass);
    check_alzn(alzn);
    check_absent(solder, hea);

    check_every_safe_phase(ti, 'Ti-Al-V', {});
    check_every_safe_phase(solder, 'solder', {});
    check_every_safe_phase(hea, 'HEA', {'FCC_A1', 'M23C6_D84'});
    check_every_safe_phase(brass, 'Cu-Sn-Zn', {});
    check_every_safe_phase(alzn, 'Al-Zn', {});
    fprintf('check_open_alloys passed\n');
end

function check_ti_liquid(database)
    T = 1000;
    y = [0.25; 0.75; 0];
    L0 = -118048 + 41.972 * T;
    L1 = -23613 + 19.704 * T;
    L2 = 34757 - 13.844 * T;
    delta = y(1) - y(2);
    expect = y(1) * y(2) * (L0 + L1 * delta + L2 * delta^2);
    out = calphad.mixing.excess_G(database, 'LIQUID', y, T);
    require(out.ok, 'Ti-Al liquid edge');
    check_close('Ti-Al liquid edge', out.G, expect);

    y3 = [1; 1; 1] / 3;
    pairs = { ...
        poly([-118048, 41.972], T) + ...
        poly([-23613, 19.704], T) * (y3(1) - y3(2)) + ...
        poly([34757, -13.844], T) * (y3(1) - y3(2))^2, ...
        poly([-78539.7392, 10.0693642], T) + 17593.7037 * (y3(1) - y3(3)), ...
        -487.022551 + 2730.75528 * (y3(2) - y3(3))};
    tern = [-120000, 0, 300000];
    expect3 = y3(1) * y3(2) * pairs{1} + y3(1) * y3(3) * pairs{2} + ...
        y3(2) * y3(3) * pairs{3} + ...
        y3(1) * y3(2) * y3(3) * (y3(1) * tern(1) + y3(2) * tern(2) + y3(3) * tern(3));
    full = calphad.mixing.excess_G(database, 'LIQUID', y3, T);
    require(full.ok, 'Ti-Al-V liquid');
    check_close('Ti-Al-V liquid', full.G, expect3);
end

function check_solder_liquid(database)
    T = 1000;
    y = [0.3; 0.7; 0; 0; 0; 0];
    L0 = 5953.61 + 14.27487 * T - 2.739828 * T * log(T);
    L1 = -4984.85 - 1.35493 * T;
    L2 = -1512.05;
    delta = y(1) - y(2);
    expect = y(1) * y(2) * (L0 + L1 * delta + L2 * delta^2);
    out = calphad.mixing.excess_G(database, 'LIQUID', y, T);
    require(out.ok, 'Ag-Bi liquid');
    check_close('Ag-Bi liquid', out.G, expect);

    edge = calphad.mixing.excess_G(database, 'LIQUID', y, 3000);
    require(edge.ok, 'solder upper limit is included');
    above = calphad.mixing.excess_G(database, 'LIQUID', y, 3000.1);
    require(~above.ok && isnan(above.G), 'solder does not extrapolate');

    y3 = [0.2; 0; 0.5; 0.3; 0; 0];
    ag = y3(1);
    cu = y3(3);
    pb = y3(4);
    ag_cu = series(ag, cu, [poly([17323.40, -4.46819], T), poly([1654.38, -2.35285], T)]);
    ag_pb = series(ag, pb, [ ...
        poly([6799.50, 44.94525, -6.350100], T), ...
        poly([-2730.60, 1.25124], T), ...
        poly([-1185.50, -0.16656], T)]);
    cu_pb = series(cu, pb, [ ...
        poly([27447.0, -4.798], T), ...
        poly([3253.1, -0.744], T), ...
        poly([4134.0, -3.302], T)]);
    tern = ag * cu * pb * (ag * -21442.5 + cu * -20328.1 + pb * -27778.9);
    mixed = calphad.mixing.excess_G(database, 'LIQUID', y3, T);
    require(mixed.ok, 'Ag-Cu-Pb liquid');
    check_close('Ag-Cu-Pb liquid', mixed.G, ag_cu + ag_pb + cu_pb + tern);
end

function check_hea_liquid(database)
    T = 1200;
    y = [1; 0; 1; 1; 0; 0; 0] / 3;
    expect = y(1) * y(3) * y(4) * 30000;
    out = calphad.mixing.excess_G(database, 'LIQUID', y, T);
    require(out.ok, 'Al-Co-Cr liquid');
    check_close('Al-Co-Cr liquid', out.G, expect);
end

function check_brass(database)
    T = 1000;
    y = [1; 1; 1] / 3;
    L0 = 2002;
    L1 = 0;
    L2 = 39275 + 30.239 * T;
    expect = y(1) * y(2) * y(3) * (y(1) * L0 + y(2) * L1 + y(3) * L2);
    out = calphad.mixing.excess_G(database, 'LIQUID', y, T);
    require(out.ok, 'Cu-Sn-Zn liquid');
    check_close('Cu-Sn-Zn liquid', out.G, expect);

    Lfcc = -105772.845 + 122.78 * T;
    fcc = calphad.mixing.excess_G(database, 'FCC_A1', {y, 1}, T);
    require(fcc.ok, 'Cu-Sn-Zn fcc');
    check_close('Cu-Sn-Zn fcc', fcc.G, y(1) * y(2) * y(3) * Lfcc);

    Lb0 = 89827.127 - 135.07 * T;
    Lb1 = 502113;
    Lb2 = 100 * T;
    bcc = calphad.mixing.excess_G(database, 'BCC_A2', {y, 1}, T);
    require(bcc.ok, 'Cu-Sn-Zn bcc');
    check_close('Cu-Sn-Zn bcc', bcc.G, ...
        y(1) * y(2) * y(3) * (y(1) * Lb0 + y(2) * Lb1 + y(3) * Lb2));
end

function check_alzn(database)
    T = 1000;
    x = 0.3;
    L = 10465.5 - 3.39259 * T;
    out = calphad.mixing.excess_G(database, 'LIQUID', [x; 1 - x], T);
    require(out.ok, 'Al-Zn liquid');
    check_close('Al-Zn liquid', out.G, x * (1 - x) * L);

    y = [0.4; 0.6];
    delta = y(1) - y(2);
    hcp = calphad.mixing.excess_G(database, 'HCP_A3', y, T);
    expect = y(1) * y(2) * ((18821.0 - 8.95255 * T) + (-702.8) * delta^3);
    require(hcp.ok, 'Al-Zn hcp');
    check_close('Al-Zn hcp', hcp.G, expect);
end

function check_absent(solder, hea)
    require(~has_interaction(solder, 'LIQUID', 0, {{'AG', 'CU', 'SN'}}), ...
        'untagged Ag-Cu-Sn ternary is absent');
    require(has_interaction(solder, 'FCC_A1', 0, {{'AG', 'SN'}, {'VA'}}), ...
        'published fcc Ag-Sn is present');
    require(~has_ref(solder, '99Din') && ~has_ref(solder, '99Lee'), ...
        'unpublished fcc updates are absent');
    require(~has_ref(hea, '16Hal7'), 'unpublished Cr-Mn-Ni tag is absent');
end

function check_records(database, label, expected)
    require(numel(database.parameters) == expected, [label ' count']);
    for k = 1:numel(database.parameters)
        parameter = database.parameters(k);
        require(ischar(parameter.ref) && ~isempty(parameter.ref), [label ' ref']);
        coeff = parameter.pieces{1}.coeff;
        require(numel(coeff) == 8 && all(isfinite(coeff)), [label ' coefficients']);
    end
end

function check_every_safe_phase(database, label, unsafe)
    seen = {};
    for k = 1:numel(database.parameters)
        name = database.parameters(k).phase;
        if any(strcmp(unsafe, name)) || any(strcmp(seen, name))
            continue
        end
        seen{end + 1} = name; %#ok<AGROW>
        out = equal_excess(database, name, 1000);
        require(out.ok && isfinite(out.G), [label ' ' name ' loads']);
    end
end

function out = equal_excess(database, phase_name, T)
    phase = [];
    for k = 1:numel(database.phases)
        if strcmp(database.phases(k).name, phase_name)
            phase = database.phases(k);
            break
        end
    end
    y = cell(1, numel(phase.constituents));
    for s = 1:numel(phase.constituents)
        n = numel(phase.constituents{s});
        y{s} = ones(n, 1) / n;
    end
    if numel(y) == 1
        y = y{1};
    end
    out = calphad.mixing.excess_G(database, phase_name, y, T);
end

function value = poly(coeff, T)
    coeff = coeff(:).';
    powers = [1, T, T * log(T), T^2, T^3, 1 / T, T^7, T^(-9)];
    value = 0;
    for k = 1:numel(coeff)
        value = value + coeff(k) * powers(k);
    end
end

function value = series(yi, yj, L)
    value = 0;
    delta = yi - yj;
    for v = 0:numel(L) - 1
        value = value + L(v + 1) * delta^v;
    end
    value = yi * yj * value;
end

function found = has_interaction(database, phase_name, degree, expected)
    found = false;
    for k = 1:numel(database.parameters)
        parameter = database.parameters(k);
        if strcmp(parameter.phase, phase_name) && parameter.degree == degree ...
                && same_const(parameter.constituent_array, expected)
            found = true;
            return
        end
    end
end

function found = has_ref(database, ref)
    found = false;
    for k = 1:numel(database.parameters)
        if strcmp(database.parameters(k).ref, ref)
            found = true;
            return
        end
    end
end

function yes = same_const(stored, expected)
    yes = numel(stored) == numel(expected);
    if ~yes
        return
    end
    for s = 1:numel(stored)
        if numel(stored{s}) ~= numel(expected{s})
            yes = false;
            return
        end
        for j = 1:numel(stored{s})
            if ~strcmp(stored{s}{j}, expected{s}{j})
                yes = false;
                return
            end
        end
    end
end

function check_close(label, got, expected)
    tol = 1e-6 * max(1, abs(expected));
    if ~isfinite(got) || abs(got - expected) > tol
        error('check_open_alloys:Mismatch', '%s: got %.16g, expected %.16g.', ...
            label, got, expected);
    end
end

function require(cond, message)
    if ~cond
        error('check_open_alloys:Mismatch', '%s', message);
    end
end
