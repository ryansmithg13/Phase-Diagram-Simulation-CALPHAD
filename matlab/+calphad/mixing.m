classdef mixing
%MIXING Ideal entropy, Redlich-Kister excess, and composition derivatives.
%   Energies are J/mol and temperature is K. Pressure is the isobaric
%   1 bar of calphad.data_model. Site fractions are independent variables:
%   these derivatives are not projected onto the simplex. The equilibrium
%   solver is what puts a constitution back on sum(y) = 1, y >= 0.
%
%   Ideal mixing on sublattice s with site ratio a is
%
%     G_ideal = RT * a * sum_i y_i ln y_i
%
%   with the limit y ln y -> 0 as y -> 0, so a pure constituent has ideal
%   energy 0. The partial derivative uses ln(max(y, LN_FLOOR)), floor
%   1e-12, which is the value the solver will see inside ln.
%
%   A binary excess parameter of degree v is
%
%     y_i y_j ^vL (y_i - y_j)^v
%
%   multiplied by every spectator site fraction (one named constituent on
%   each other sublattice). Constituent order is the order stored on the
%   parameter: the difference is first minus second. ^vL is an SGTE
%   temperature polynomial, the same eight coefficients as GHSER.
%
%   A ternary parameter uses the Muggianu extrapolation. For constituent
%   order (i, j, k) and stored orders v = 0, 1, 2,
%
%     y_i y_j y_k * y'_m * ^vL ,   m = the (v+1)th constituent
%     y'_m = y_m + (1 - y_i - y_j - y_k) / 3
%
%   If the only stored order is 0, orders 1 and 2 are the same L. Their
%   corrected fractions sum to 1, so the term is the symmetric product
%   y_i y_j y_k L. Missing higher orders are not invented when any order
%   above 0 is stored. Reciprocal parameters (two sublattices that each
%   mix) are rejected; this step stops at three constituents.
%
%   Excess enthalpy follows because the excess energy is linear in L:
%   H_excess is the same composition polynomial with each L replaced by
%   L - T dL/dT. Ideal enthalpy of mixing is 0, so H_mix = H_excess.
%   binary_mixing and ternary_mixing report enthalpy only when L is passed
%   as SGTE coefficients (coefficients = true). excess_G always does,
%   because the database stores the polynomials.

    properties (Constant)
        LN_FLOOR = 1e-12
    end

    methods (Static)
        function parameter = L_parameter(phase_name, constituents, degree, coefficients, ref, T_low, T_high)
        %L_PARAMETER An L record whose pieces are one short temperature polynomial.
        %   coefficients is a, b, c, ... in the SGTE order, length 1 to 8.
        %   Missing powers are zero. T_low and T_high are the piece limits in K.
            if nargin < 5
                ref = '';
            end
            if nargin < 7
                error('calphad:InvalidRecord', ...
                    'L_parameter needs coefficients, a source tag, and T_low, T_high.');
            end
            coeff = calphad.mixing.pad_coefficients(coefficients);
            parameter = calphad.data_model.parameter_record('L', phase_name, ...
                constituents, degree, ...
                calphad.data_model.piece(T_low, T_high, coeff), ref);
        end

        function out = ideal_mixing(site_fractions, site_ratios, T)
        %IDEAL_MIXING RT * sum_s a(s) * sum_i y_i ln y_i, and partial dG/dy.
        %   site_fractions is a vector (one sublattice) or one vector per
        %   sublattice. site_ratios has one positive number per sublattice.
        %   out.dG_dy matches that layout. out.H is 0. out.ok is false when
        %   T is not a positive finite temperature; the fields are then NaN.
            [T, tok] = calphad.mixing.temperature_ok(T);
            [y, numeric_shape] = calphad.mixing.parse_fractions(site_fractions);
            ratios = calphad.mixing.parse_ratios(site_ratios, numel(y));
            out = calphad.mixing.empty_ideal(y, numeric_shape);
            if ~tok
                out = calphad.mixing.nan_ideal(out);
                return
            end
            G = 0;
            dG = cell(1, numel(y));
            for s = 1:numel(y)
                [gs, dgs] = calphad.mixing.ideal_one(y{s}, ratios(s), T);
                G = G + gs;
                dG{s} = dgs;
            end
            out.ok = true;
            out.G = G;
            out.H = 0;
            out.dG_dy = calphad.mixing.restore_shape(dG, numeric_shape);
            out.dH_dy = calphad.mixing.restore_shape(calphad.mixing.zero_cells(y), numeric_shape);
        end

        function out = redlich_kister(yi, yj, L)
        %REDLICH_KISTER Excess of one pair and partials in each site fraction.
        %   L is [^0L, ^1L, ...] already evaluated at T. The power is
        %   (yi - yj)^v, v starting at 0. Partials hold the other fraction fixed.
            [yi, yj] = calphad.mixing.pair_fractions(yi, yj);
            values = calphad.mixing.value_row(L, 'Redlich-Kister L');
            [G, dGi, dGj] = calphad.mixing.series_excess(yi, yj, values);
            out.G = G;
            out.dG_dyi = dGi;
            out.dG_dyj = dGj;
        end

        function out = ternary_interaction(y, L)
        %TERNARY_INTERACTION Site-fraction product for three constituents.
        %   y is [y_i, y_j, y_k] in parameter order. A scalar L, or a
        %   length-1 L, is the symmetric product y_i y_j y_k L. A length-3
        %   L is orders 0, 1, 2 in the Muggianu form; NaN means that order
        %   is not stored. If only order 0 is present, the symmetric
        %   product is used.
            y = calphad.mixing.three_fractions(y);
            values = calphad.mixing.ternary_values(L);
            [G, dG] = calphad.mixing.ternary_excess(y, values);
            out.G = G;
            out.dG_dy = dG.';
        end

        function out = binary_mixing(x, T, L, coefficients)
        %BINARY_MIXING Substitutional binary mixing, x = mole fraction of the second constituent.
        %   The first constituent is 1-x. L is [^0L, ^1L, ...] at this T.
        %   Pass coefficients = true when each row of L is SGTE coefficients
        %   (a, b, ...), one row per Redlich-Kister order; enthalpy is then
        %   filled in. Partials dG_dy are [first, second] at fixed partner.
        %   dG_dx is dG/d(second) along x_first = 1-x.
            if nargin < 4
                coefficients = false;
            end
            x = calphad.mixing.binary_fraction(x);
            [T, tok] = calphad.mixing.temperature_ok(T);
            out = calphad.mixing.empty_binary();
            if ~tok
                return
            end
            [values, enthalpy_L, known] = calphad.mixing.expand_orders(L, T, coefficients);
            yi = 1 - x;
            yj = x;
            [Gid, d_id] = calphad.mixing.ideal_one([yi; yj], 1, T);
            [Gex, dGi, dGj] = calphad.mixing.series_excess(yi, yj, values);
            out.ok = true;
            out.x = x;
            out.G_ideal = Gid;
            out.G_excess = Gex;
            out.G_mix = Gid + Gex;
            out.enthalpy_known = known;
            out.dG_dy_ideal = d_id.';
            out.dG_dy_excess = [dGi, dGj];
            out.dG_dy = out.dG_dy_ideal + out.dG_dy_excess;
            out.dG_dx_ideal = d_id(2) - d_id(1);
            out.dG_dx_excess = dGj - dGi;
            out.dG_dx = out.dG_dx_ideal + out.dG_dx_excess;
            if known
                [Hex, dHi, dHj] = calphad.mixing.series_excess(yi, yj, enthalpy_L);
                out.H_excess = Hex;
                out.H_mix = Hex;
                out.dH_dy = [dHi, dHj];
                out.dH_dx = dHj - dHi;
            end
        end

        function out = ternary_mixing(x, T, pair_L, ternary_L, coefficients)
        %TERNARY_MIXING Substitutional ternary mixing for site fractions x (length 3).
        %   pair_L is {L12, L13, L23}. Each L is a Redlich-Kister value row,
        %   and the difference is first minus second in that pair's order
        %   (x1-x2, x1-x3, x2-x3). ternary_L is the ternary interaction
        %   accepted by ternary_interaction. coefficients = true means every
        %   block is SGTE coefficient rows instead of values at T.
            if nargin < 4
                ternary_L = [];
            end
            if nargin < 5
                coefficients = false;
            end
            x = calphad.mixing.three_fractions(x);
            [T, tok] = calphad.mixing.temperature_ok(T);
            out = calphad.mixing.empty_ternary();
            if ~tok
                return
            end
            pairs = calphad.mixing.three_pairs(pair_L);
            [Gid, d_id] = calphad.mixing.ideal_one(x, 1, T);
            Gex = 0;
            Hex = 0;
            d_ex = zeros(3, 1);
            d_h = zeros(3, 1);
            known = true;
            ends = [1 2; 1 3; 2 3];
            for p = 1:3
                [values, enthalpy_L, this_known] = calphad.mixing.expand_orders( ...
                    pairs{p}, T, coefficients);
                known = known && this_known;
                [g, dgi, dgj] = calphad.mixing.series_excess(x(ends(p, 1)), x(ends(p, 2)), values);
                Gex = Gex + g;
                d_ex(ends(p, 1)) = d_ex(ends(p, 1)) + dgi;
                d_ex(ends(p, 2)) = d_ex(ends(p, 2)) + dgj;
                if this_known
                    [h, dhi, dhj] = calphad.mixing.series_excess( ...
                        x(ends(p, 1)), x(ends(p, 2)), enthalpy_L);
                    Hex = Hex + h;
                    d_h(ends(p, 1)) = d_h(ends(p, 1)) + dhi;
                    d_h(ends(p, 2)) = d_h(ends(p, 2)) + dhj;
                end
            end
            if isempty(ternary_L)
                t_values = [NaN, NaN, NaN];
                t_enthalpy = t_values;
                t_known = true;
            else
                [t_values, t_enthalpy, t_known] = calphad.mixing.expand_ternary( ...
                    ternary_L, T, coefficients);
                known = known && t_known;
            end
            [gt, dgt] = calphad.mixing.ternary_excess(x, t_values);
            Gex = Gex + gt;
            d_ex = d_ex + dgt;
            if t_known && ~isempty(ternary_L)
                [ht, dht] = calphad.mixing.ternary_excess(x, t_enthalpy);
                Hex = Hex + ht;
                d_h = d_h + dht;
            end
            out.ok = true;
            out.G_ideal = Gid;
            out.G_excess = Gex;
            out.G_mix = Gid + Gex;
            out.enthalpy_known = known;
            out.dG_dy_ideal = d_id.';
            out.dG_dy_excess = d_ex.';
            out.dG_dy = (d_id + d_ex).';
            if known
                out.H_excess = Hex;
                out.H_mix = Hex;
                out.dH_dy = d_h.';
            end
        end

        function out = excess_G(database, phase, site_fractions, T)
        %EXCESS_G Sum of stored L parameters for one phase, including spectators.
        %   phase is a name or a phase record. site_fractions is a vector
        %   when the phase has one sublattice, otherwise one vector per
        %   sublattice, ordered as the phase constituents. out.dG_dy and
        %   out.dH_dy are cells of column vectors. out.ok is false outside
        %   a parameter's temperature pieces; nothing is extrapolated.
            phase = calphad.mixing.resolve_phase(database, phase);
            [T, tok] = calphad.mixing.temperature_ok(T);
            y = calphad.mixing.phase_fractions(phase, site_fractions);
            out = calphad.mixing.empty_excess(y);
            if ~tok
                return
            end
            [terms, ok] = calphad.mixing.collect_terms(database, phase, T);
            if ~ok
                return
            end
            [G, H, dG, dH] = calphad.mixing.sum_terms(terms, y);
            out.ok = true;
            out.G = G;
            out.H = H;
            out.dG_dy = dG;
            out.dH_dy = dH;
            out.enthalpy_known = true;
        end

        function out = dG_dy(database, phase, site_fractions, T)
        %DG_DY Partials of ideal and excess mixing with respect to every site fraction.
        %   Reference is added only for a one-sublattice phase whose every
        %   constituent has a G end-member in range. A compound-energy
        %   reference surface (several sublattices) is not formed here.
        %   out.dG_dy is ideal + excess, plus reference when reference_ok.
        %   Ideal enthalpy is 0, so H_mix equals H_excess.
            phase = calphad.mixing.resolve_phase(database, phase);
            y = calphad.mixing.phase_fractions(phase, site_fractions);
            ideal = calphad.mixing.ideal_mixing(y, phase.site_ratios, T);
            excess = calphad.mixing.excess_G(database, phase, y, T);
            [Gref, dref, reference_ok, reference_defined] = calphad.mixing.reference_one( ...
                database, phase, y, T);
            out.ok = ideal.ok && excess.ok && ~(reference_defined && ~reference_ok);
            out.G_ideal = ideal.G;
            out.G_excess = excess.G;
            out.H_excess = excess.H;
            out.H_mix = excess.H;
            out.enthalpy_known = excess.enthalpy_known;
            out.dG_ideal = calphad.mixing.as_columns(ideal.dG_dy, y);
            out.dG_excess = excess.dG_dy;
            out.dH_excess = excess.dH_dy;
            out.reference_ok = reference_ok;
            out.G_reference = Gref;
            out.dG_reference = dref;
            if ~out.ok
                out.G_mix = NaN;
                out.dG_dy = calphad.mixing.nan_cells(y);
                return
            end
            out.G_mix = ideal.G + excess.G;
            total = calphad.mixing.add_cells(out.dG_ideal, excess.dG_dy);
            if reference_ok
                out.G_mix = out.G_mix + Gref;
                out.G_reference = Gref;
                total = calphad.mixing.add_cells(total, dref);
            end
            out.dG_dy = total;
        end
    end

    methods (Static, Access = private)
        function [T, ok] = temperature_ok(T)
            if ~isscalar(T) || ~isnumeric(T) || ~isreal(T)
                error('calphad:InvalidTemperature', ...
                    'T must be a real scalar temperature in kelvin.');
            end
            T = double(T);
            ok = isfinite(T) && T > 0;
        end

        function coeff = pad_coefficients(coefficients)
            if ~isnumeric(coefficients) || ~isreal(coefficients) || ~isvector(coefficients)
                error('calphad:InvalidRecord', ...
                    'Interaction coefficients must be a real vector.');
            end
            row = double(coefficients(:).');
            if isempty(row) || numel(row) > 8 || any(~isfinite(row))
                error('calphad:InvalidRecord', ...
                    'An interaction polynomial has from 1 to 8 finite SGTE coefficients.');
            end
            coeff = zeros(1, 8);
            coeff(1:numel(row)) = row;
        end

        function [y, numeric_shape] = parse_fractions(site_fractions)
            numeric_shape = [];
            if isnumeric(site_fractions)
                numeric_shape = size(site_fractions);
                y = {calphad.mixing.fraction_column(site_fractions, 'site fractions')};
                return
            end
            if ~iscell(site_fractions) || isempty(site_fractions)
                error('calphad:InvalidSiteFraction', ...
                    'Site fractions are a numeric vector or one vector per sublattice.');
            end
            y = cell(1, numel(site_fractions));
            for s = 1:numel(site_fractions)
                y{s} = calphad.mixing.fraction_column(site_fractions{s}, 'site fractions');
            end
        end

        function column = fraction_column(values, label)
            if ~isnumeric(values) || ~isreal(values) || isempty(values) || ~isvector(values)
                error('calphad:InvalidSiteFraction', '%s must be a real vector.', label);
            end
            column = double(values(:));
            if any(~isfinite(column)) || any(column < 0)
                error('calphad:InvalidSiteFraction', ...
                    '%s must be finite and nonnegative.', label);
            end
        end

        function ratios = parse_ratios(site_ratios, n_sub)
            if ~isnumeric(site_ratios) || ~isreal(site_ratios) || ~isvector(site_ratios)
                error('calphad:InvalidRecord', 'Site ratios must be a real vector.');
            end
            ratios = double(site_ratios(:).');
            if numel(ratios) ~= n_sub || any(~isfinite(ratios)) || any(ratios <= 0)
                error('calphad:InvalidRecord', ...
                    'Site ratios must be positive and match the sublattice count.');
            end
        end

        function restored = restore_shape(cells, numeric_shape)
            if isempty(numeric_shape)
                restored = cells;
                return
            end
            restored = reshape(cells{1}, numeric_shape);
        end

        function y = phase_fractions(phase, site_fractions)
            [y, ~] = calphad.mixing.parse_fractions(site_fractions);
            if numel(y) ~= numel(phase.constituents)
                error('calphad:InvalidSiteFraction', ...
                    'Phase %s has %d sublattices and received %d site-fraction lists.', ...
                    phase.name, numel(phase.constituents), numel(y));
            end
            for s = 1:numel(y)
                if numel(y{s}) ~= numel(phase.constituents{s})
                    error('calphad:InvalidSiteFraction', ...
                        'Phase %s sublattice %d has %d constituents and received %d fractions.', ...
                        phase.name, s, numel(phase.constituents{s}), numel(y{s}));
                end
            end
        end

        function phase = resolve_phase(database, phase)
            if ischar(phase) || (isstring(phase) && isscalar(phase))
                phase = calphad.data_model.find_phase(database, phase);
            elseif ~isstruct(phase) || ~isscalar(phase) || ~isfield(phase, 'constituents')
                error('calphad:InvalidRecord', 'Phase must be a name or a phase record.');
            end
        end

        function [G, dG] = ideal_one(y, site_ratio, T)
            R = calphad.data_model.R;
            scale = R * T * site_ratio;
            G = 0;
            dG = zeros(numel(y), 1);
            floor_y = calphad.mixing.LN_FLOOR;
            for i = 1:numel(y)
                if y(i) > 0
                    G = G + y(i) * log(y(i));
                end
                yln = y(i);
                if yln < floor_y
                    yln = floor_y;
                end
                dG(i) = scale * (log(yln) + 1);
            end
            G = scale * G;
        end

        function [yi, yj] = pair_fractions(yi, yj)
            yi = calphad.mixing.one_fraction(yi, 'yi');
            yj = calphad.mixing.one_fraction(yj, 'yj');
        end

        function value = one_fraction(value, label)
            if ~isscalar(value) || ~isnumeric(value) || ~isreal(value) || ~isfinite(value) || value < 0
                error('calphad:InvalidSiteFraction', ...
                    '%s must be a finite nonnegative scalar.', label);
            end
            value = double(value);
        end

        function x = binary_fraction(x)
            if ~isscalar(x) || ~isnumeric(x) || ~isreal(x) || ~isfinite(x) || x < 0 || x > 1
                error('calphad:InvalidSiteFraction', ...
                    'Binary mole fraction x must lie in [0, 1].');
            end
            x = double(x);
        end

        function y = three_fractions(y)
            y = calphad.mixing.fraction_column(y, 'ternary fractions');
            if numel(y) ~= 3
                error('calphad:InvalidSiteFraction', ...
                    'A ternary interaction needs three site fractions.');
            end
        end

        function values = value_row(L, label)
            if ~isnumeric(L) || ~isreal(L) || isempty(L) || ~isvector(L) || any(~isfinite(L(:)))
                error('calphad:InvalidRecord', '%s must be a finite real vector.', label);
            end
            values = double(L(:).');
        end

        function values = ternary_values(L)
            if ~isnumeric(L) || ~isreal(L) || isempty(L) || ~isvector(L)
                error('calphad:InvalidRecord', ...
                    'A ternary L is a scalar or a length-3 vector.');
            end
            values = double(L(:).');
            if isscalar(values)
                values = [values, NaN, NaN];
                return
            end
            if numel(values) ~= 3 || (~isnan(values(1)) && ~isfinite(values(1)))
                error('calphad:InvalidRecord', ...
                    'A ternary L is one value, or three values with NaN for a missing order.');
            end
            for k = 1:3
                if ~isnan(values(k)) && ~isfinite(values(k))
                    error('calphad:InvalidRecord', ...
                        'A stored ternary order must be a finite number.');
                end
            end
        end

        function pairs = three_pairs(pair_L)
            if ~iscell(pair_L) || numel(pair_L) ~= 3
                error('calphad:InvalidRecord', ...
                    'Binary pair parameters are a cell {L12, L13, L23}.');
            end
            pairs = cell(1, 3);
            for p = 1:3
                if isempty(pair_L{p})
                    pairs{p} = 0;
                else
                    pairs{p} = pair_L{p};
                end
            end
        end

        function [G, dGi, dGj] = series_excess(yi, yj, values)
            G = 0;
            dGi = 0;
            dGj = 0;
            for v = 0:numel(values) - 1
                [g, di, dj] = calphad.mixing.one_order(yi, yj, values(v + 1), v);
                G = G + g;
                dGi = dGi + di;
                dGj = dGj + dj;
            end
        end

        function [G, dGi, dGj] = one_order(yi, yj, L, degree)
            if isnan(L)
                G = 0;
                dGi = 0;
                dGj = 0;
                return
            end
            difference = yi - yj;
            if degree == 0
                power = 1;
                dpower = 0;
            else
                power = calphad.mixing.real_power(difference, degree);
                if degree == 1
                    dpower = 1;
                else
                    dpower = degree * calphad.mixing.real_power(difference, degree - 1);
                end
            end
            series = L * power;
            dseries = L * dpower;
            G = yi * yj * series;
            dGi = yj * series + yi * yj * dseries;
            dGj = yi * series - yi * yj * dseries;
        end

        function [G, dG] = ternary_excess(y, values)
            present = ~isnan(values);
            if ~any(present)
                G = 0;
                dG = zeros(3, 1);
                return
            end
            if present(1) && ~present(2) && ~present(3)
                [G, dG] = calphad.mixing.symmetric_product(y, values(1));
                return
            end
            [G, dG] = calphad.mixing.muggianu_orders(y, values);
        end

        function [G, dG] = symmetric_product(y, L)
            G = y(1) * y(2) * y(3) * L;
            dG = [y(2) * y(3) * L; y(1) * y(3) * L; y(1) * y(2) * L];
        end

        function [G, dG] = muggianu_orders(y, values)
            total = y(1) + y(2) + y(3);
            product = y(1) * y(2) * y(3);
            dproduct = zeros(3, 1);
            for k = 1:3
                dproduct(k) = calphad.mixing.product_except(y, k);
            end
            G = 0;
            dG = zeros(3, 1);
            for v = 0:2
                if isnan(values(v + 1))
                    continue
                end
                corrected = y(v + 1) + (1 - total) / 3;
                Lv = values(v + 1);
                G = G + product * corrected * Lv;
                for k = 1:3
                    dcorrected = -1 / 3;
                    if k == v + 1
                        dcorrected = dcorrected + 1;
                    end
                    dG(k) = dG(k) + Lv * (dproduct(k) * corrected + product * dcorrected);
                end
            end
        end

        function value = product_except(y, skip)
            value = 1;
            for i = 1:numel(y)
                if i ~= skip
                    value = value * y(i);
                end
            end
        end

        function value = real_power(base, exponent)
            value = 1;
            for k = 1:exponent
                value = value * base;
            end
        end

        function [values, enthalpy_L, known] = expand_orders(L, T, coefficients)
            if ~coefficients
                values = calphad.mixing.value_row(L, 'L');
                enthalpy_L = nan(size(values));
                known = false;
                return
            end
            rows = calphad.mixing.coefficient_rows(L);
            values = zeros(1, size(rows, 1));
            enthalpy_L = zeros(1, size(rows, 1));
            for k = 1:size(rows, 1)
                [values(k), enthalpy_L(k)] = calphad.mixing.enthalpy_coefficient(rows(k, :), T);
            end
            known = true;
        end

        function [values, enthalpy_L, known] = expand_ternary(L, T, coefficients)
            if ~coefficients
                values = calphad.mixing.ternary_values(L);
                enthalpy_L = nan(size(values));
                known = false;
                return
            end
            rows = calphad.mixing.coefficient_rows(L);
            if size(rows, 1) == 1
                [Lv, Lh] = calphad.mixing.enthalpy_coefficient(rows(1, :), T);
                values = [Lv, NaN, NaN];
                enthalpy_L = [Lh, NaN, NaN];
                known = true;
                return
            end
            if size(rows, 1) ~= 3
                error('calphad:InvalidRecord', ...
                    'Ternary coefficients are one row (symmetric) or three rows (orders 0, 1, 2).');
            end
            values = zeros(1, 3);
            enthalpy_L = zeros(1, 3);
            for k = 1:3
                [values(k), enthalpy_L(k)] = calphad.mixing.enthalpy_coefficient(rows(k, :), T);
            end
            known = true;
        end

        function rows = coefficient_rows(L)
            if ~isnumeric(L) || ~isreal(L) || isempty(L)
                error('calphad:InvalidRecord', 'SGTE interaction coefficients must be real numbers.');
            end
            if isvector(L)
                rows = double(L(:).');
            else
                rows = double(L);
            end
            if size(rows, 2) > 8 || any(~isfinite(rows(:)))
                error('calphad:InvalidRecord', ...
                    'Each interaction order has at most eight finite SGTE coefficients.');
            end
            padded = zeros(size(rows, 1), 8);
            padded(:, 1:size(rows, 2)) = rows;
            rows = padded;
        end

        function [L_value, L_enthalpy] = enthalpy_coefficient(coeff, T)
            piece = calphad.data_model.piece(T / 2, T * 2, coeff);
            [L_value, ok] = calphad.gibbs.eval_pieces({piece}, T);
            [dL, ok_d] = calphad.gibbs.eval_pieces_dT({piece}, T);
            if ~ok || ~ok_d
                error('calphad:InvalidTemperature', ...
                    'Could not evaluate an interaction polynomial at T = %g K.', T);
            end
            L_enthalpy = L_value - T * dL;
        end

        function [terms, ok] = collect_terms(database, phase, T)
            terms = {};
            groups = {};
            ok = true;
            if ~isfield(database, 'parameters') || isempty(database.parameters)
                return
            end
            for k = 1:numel(database.parameters)
                parameter = database.parameters(k);
                if ~strcmp(parameter.kind, 'L') || ~strcmp(parameter.phase, phase.name)
                    continue
                end
                [L_value, dL, in_range] = calphad.mixing.eval_L(parameter, T, database);
                if ~in_range
                    ok = false;
                    terms = {};
                    return
                end
                info = calphad.mixing.classify_interaction(parameter, phase);
                parameter.L_value = L_value;
                parameter.L_enthalpy = L_value - T * dL;
                if info.n == 2
                    term.info = info;
                    term.orders = parameter;
                    term.ternary = false;
                    terms{end + 1} = term; %#ok<AGROW>
                else
                    groups = calphad.mixing.store_ternary(groups, parameter, info);
                end
            end
            for g = 1:numel(groups)
                term.info = groups{g}.info;
                term.orders = groups{g}.orders;
                term.ternary = true;
                terms{end + 1} = term; %#ok<AGROW>
            end
        end

        function [L_value, dL, ok] = eval_L(parameter, T, database)
            [L_value, ok] = calphad.gibbs.eval_pieces(parameter.pieces, T, database);
            if ~ok
                dL = NaN;
                return
            end
            [dL, ok_d] = calphad.gibbs.eval_pieces_dT(parameter.pieces, T, database);
            ok = ok && ok_d;
            if ~ok
                dL = NaN;
            end
        end

        function info = classify_interaction(parameter, phase)
            counts = zeros(1, numel(parameter.constituent_array));
            for s = 1:numel(counts)
                counts(s) = numel(parameter.constituent_array{s});
            end
            mixing_sites = find(counts > 1);
            if isempty(mixing_sites)
                error('calphad:NotSubstitutional', ...
                    'L parameter on %s does not name an interacting pair or triplet.', phase.name);
            end
            if numel(mixing_sites) > 1
                error('calphad:NotSubstitutional', ...
                    'Reciprocal L parameters are not evaluated in this mixing step (%s).', ...
                    phase.name);
            end
            site = mixing_sites(1);
            names = parameter.constituent_array{site};
            if numel(names) > 3
                error('calphad:NotSubstitutional', ...
                    'Phase %s has an interaction of more than three constituents.', phase.name);
            end
            if numel(names) == 3 && (parameter.degree < 0 || parameter.degree > 2)
                error('calphad:InvalidRecord', ...
                    'A ternary interaction degree on %s must be 0, 1, or 2.', phase.name);
            end
            info.site = site;
            info.n = numel(names);
            info.indices = zeros(1, numel(names));
            for k = 1:numel(names)
                info.indices(k) = calphad.mixing.constituent_index(phase, site, names{k});
            end
            info.spec_sites = [];
            info.spec_index = [];
            for s = 1:numel(parameter.constituent_array)
                if s == site
                    continue
                end
                info.spec_sites(end + 1) = s; %#ok<AGROW>
                info.spec_index(end + 1) = calphad.mixing.constituent_index( ...
                    phase, s, parameter.constituent_array{s}{1}); %#ok<AGROW>
            end
            info.key = calphad.mixing.interaction_key(parameter);
        end

        function index = constituent_index(phase, site, name)
            index = find(strcmp(phase.constituents{site}, name), 1);
            if isempty(index)
                error('calphad:InvalidRecord', ...
                    'Species %s is not on %s sublattice %d.', name, phase.name, site);
            end
        end

        function key = interaction_key(parameter)
            parts = cell(1, numel(parameter.constituent_array));
            for s = 1:numel(parts)
                parts{s} = strjoin(parameter.constituent_array{s}, ',');
            end
            key = strjoin(parts, ':');
        end

        function groups = store_ternary(groups, parameter, info)
            for g = 1:numel(groups)
                if strcmp(groups{g}.info.key, info.key)
                    groups{g}.orders{end + 1} = parameter; %#ok<AGROW>
                    return
                end
            end
            group.info = info;
            group.orders = {parameter};
            groups{end + 1} = group; %#ok<AGROW>
        end

        function [G, H, dG, dH] = sum_terms(terms, y)
            G = 0;
            H = 0;
            dG = calphad.mixing.zero_cells(y);
            dH = calphad.mixing.zero_cells(y);
            for k = 1:numel(terms)
                term = terms{k};
                if term.ternary
                    [g, dg, h, dh] = calphad.mixing.ternary_term(term, y);
                else
                    [g, dg, h, dh] = calphad.mixing.binary_term(term, y);
                end
                G = G + g;
                H = H + h;
                dG = calphad.mixing.add_cells(dG, dg);
                dH = calphad.mixing.add_cells(dH, dh);
            end
        end

        function [G, dG, H, dH] = binary_term(term, y)
            info = term.info;
            parameter = term.orders;
            yi = y{info.site}(info.indices(1));
            yj = y{info.site}(info.indices(2));
            [g, dgi, dgj] = calphad.mixing.one_order( ...
                yi, yj, parameter.L_value, parameter.degree);
            [h, dhi, dhj] = calphad.mixing.one_order( ...
                yi, yj, parameter.L_enthalpy, parameter.degree);
            [G, dG] = calphad.mixing.scale_spectators(g, [dgi; dgj], y, info);
            [H, dH] = calphad.mixing.scale_spectators(h, [dhi; dhj], y, info);
        end

        function [G, dG, H, dH] = ternary_term(term, y)
            info = term.info;
            values = [NaN, NaN, NaN];
            enthalpy = [NaN, NaN, NaN];
            for k = 1:numel(term.orders)
                degree = term.orders{k}.degree;
                if degree ~= floor(degree) || degree < 0 || degree > 2
                    error('calphad:InvalidRecord', ...
                        'A ternary interaction degree must be 0, 1, or 2.');
                end
                slot = degree + 1;
                if ~isnan(values(slot))
                    error('calphad:Ambiguous', ...
                        'Duplicate ternary order on %s.', info.key);
                end
                values(slot) = term.orders{k}.L_value;
                enthalpy(slot) = term.orders{k}.L_enthalpy;
            end
            fractions = zeros(3, 1);
            for k = 1:3
                fractions(k) = y{info.site}(info.indices(k));
            end
            [g, dg] = calphad.mixing.ternary_excess(fractions, values);
            [h, dh] = calphad.mixing.ternary_excess(fractions, enthalpy);
            [G, dG] = calphad.mixing.scale_spectators(g, dg, y, info);
            [H, dH] = calphad.mixing.scale_spectators(h, dh, y, info);
        end

        function [G, dG] = scale_spectators(G0, dG0, y, info)
            spectator = 1;
            for k = 1:numel(info.spec_sites)
                spectator = spectator * y{info.spec_sites(k)}(info.spec_index(k));
            end
            G = spectator * G0;
            dG = calphad.mixing.zero_cells(y);
            for k = 1:numel(info.indices)
                dG{info.site}(info.indices(k)) = spectator * dG0(k);
            end
            for k = 1:numel(info.spec_sites)
                others = 1;
                for j = 1:numel(info.spec_sites)
                    if j ~= k
                        others = others * y{info.spec_sites(j)}(info.spec_index(j));
                    end
                end
                dG{info.spec_sites(k)}(info.spec_index(k)) = others * G0;
            end
        end

        function [G, dG, ok, defined] = reference_one(database, phase, y, T)
            defined = false;
            ok = false;
            G = 0;
            dG = calphad.mixing.zero_cells(y);
            if numel(phase.constituents) ~= 1 || ~isfield(database, 'parameters')
                return
            end
            names = phase.constituents{1};
            records = cell(1, numel(names));
            for i = 1:numel(names)
                found = calphad.mixing.find_endmember(database, phase.name, names{i});
                if isempty(found)
                    return
                end
                records{i} = found;
            end
            defined = true;
            [~, tok] = calphad.mixing.temperature_ok(T);
            if ~tok
                return
            end
            for i = 1:numel(names)
                [Gi, this_ok] = calphad.gibbs.eval_pieces(records{i}.pieces, T, database);
                if ~this_ok
                    return
                end
                G = G + y{1}(i) * Gi;
                dG{1}(i) = Gi;
            end
            ok = true;
        end

        function parameter = find_endmember(database, phase_name, constituent)
            parameter = [];
            if isempty(database.parameters)
                return
            end
            for k = 1:numel(database.parameters)
                candidate = database.parameters(k);
                if ~strcmp(candidate.kind, 'G') || ~strcmp(candidate.phase, phase_name)
                    continue
                end
                if candidate.degree ~= 0 || numel(candidate.constituent_array) ~= 1
                    continue
                end
                if numel(candidate.constituent_array{1}) == 1 && ...
                        strcmp(candidate.constituent_array{1}{1}, constituent)
                    parameter = candidate;
                    return
                end
            end
        end

        function cells = zero_cells(y)
            cells = cell(1, numel(y));
            for s = 1:numel(y)
                cells{s} = zeros(numel(y{s}), 1);
            end
        end

        function cells = nan_cells(y)
            cells = cell(1, numel(y));
            for s = 1:numel(y)
                cells{s} = nan(numel(y{s}), 1);
            end
        end

        function total = add_cells(left, right)
            total = cell(1, numel(left));
            for s = 1:numel(left)
                total{s} = left{s} + right{s};
            end
        end

        function columns = as_columns(dG, y)
            if iscell(dG)
                columns = dG;
                return
            end
            columns = {dG(:)};
            if numel(columns{1}) ~= numel(y{1})
                error('calphad:InvalidSiteFraction', ...
                    'Ideal derivative does not match the site-fraction list.');
            end
        end

        function out = empty_ideal(y, numeric_shape)
            out.ok = false;
            out.G = 0;
            out.H = 0;
            out.dG_dy = calphad.mixing.restore_shape(calphad.mixing.zero_cells(y), numeric_shape);
            out.dH_dy = out.dG_dy;
        end

        function out = nan_ideal(out)
            out.G = NaN;
            out.H = NaN;
            out.dG_dy = calphad.mixing.nan_like(out.dG_dy);
            out.dH_dy = calphad.mixing.nan_like(out.dH_dy);
        end

        function values = nan_like(values)
            if iscell(values)
                for s = 1:numel(values)
                    values{s} = nan(size(values{s}));
                end
            else
                values = nan(size(values));
            end
        end

        function out = empty_binary()
            out.ok = false;
            out.x = NaN;
            out.G_ideal = NaN;
            out.G_excess = NaN;
            out.G_mix = NaN;
            out.H_excess = NaN;
            out.H_mix = NaN;
            out.enthalpy_known = false;
            out.dG_dy_ideal = [NaN, NaN];
            out.dG_dy_excess = [NaN, NaN];
            out.dG_dy = [NaN, NaN];
            out.dH_dy = [NaN, NaN];
            out.dG_dx_ideal = NaN;
            out.dG_dx_excess = NaN;
            out.dG_dx = NaN;
            out.dH_dx = NaN;
        end

        function out = empty_ternary()
            out.ok = false;
            out.G_ideal = NaN;
            out.G_excess = NaN;
            out.G_mix = NaN;
            out.H_excess = NaN;
            out.H_mix = NaN;
            out.enthalpy_known = false;
            out.dG_dy_ideal = [NaN, NaN, NaN];
            out.dG_dy_excess = [NaN, NaN, NaN];
            out.dG_dy = [NaN, NaN, NaN];
            out.dH_dy = [NaN, NaN, NaN];
        end

        function out = empty_excess(y)
            out.ok = false;
            out.G = NaN;
            out.H = NaN;
            out.enthalpy_known = false;
            out.dG_dy = calphad.mixing.nan_cells(y);
            out.dH_dy = calphad.mixing.nan_cells(y);
        end
    end
end
