classdef equilibrium
%EQUILIBRIUM Lower convex hull, lever rule, and Gibbs-energy minimization.
%   A binary equilibrium is the lower convex hull of G per mole of atoms
%   versus atom fraction. An edge that joins two phases, or two compositions
%   of one phase across a miscibility gap, is a tie-line. The lever rule
%   gives the atom fractions of those phases.
%
%   Three or more components use the same constrained minimum. Grid points
%   are temporary compounds. The lowest combination that meets the mass
%   balance is the start, and a short Hillert step then holds the chemical
%   potentials fixed while each phase constitution is improved and the
%   amounts are solved again. Octave has no fmincon; the step is Newton
%   with backtracking on the site fractions.
%
%   Energies are J/mol of atoms on the hull and J per formula unit inside
%   a phase. The gas constant and the 1 bar pressure are calphad.data_model.

    methods (Static)
        function hull = binary_lower_hull(x, G, labels)
        %BINARY_LOWER_HULL Lower convex hull of (x, G) samples.
        %   labels names the phase of each sample. Collinear and higher
        %   points are not vertices. hull.x and hull.G are the vertices
        %   from left to right. hull.tie is true when consecutive vertices
        %   are a tie-line rather than neighboring samples of one phase.
            x = double(x(:));
            G = double(G(:));
            if numel(x) ~= numel(G)
                error('calphad:InvalidRecord', 'x and G must have the same length.');
            end
            if nargin < 3 || isempty(labels)
                labels = cell(numel(x), 1);
                for k = 1:numel(x)
                    labels{k} = '';
                end
            else
                labels = labels(:);
            end
            keep = isfinite(x) & isfinite(G);
            x = x(keep);
            G = G(keep);
            labels = labels(keep);
            [x, order] = sort(x);
            G = G(order);
            labels = labels(order);
            packed_x = [];
            packed_G = [];
            packed_label = {};
            for k = 1:numel(x)
                if ~isempty(packed_x) && abs(x(k) - packed_x(end)) <= 1e-12
                    if G(k) < packed_G(end)
                        packed_G(end) = G(k);
                        packed_label{end} = labels{k};
                    end
                else
                    packed_x(end + 1) = x(k); %#ok<AGROW>
                    packed_G(end + 1) = G(k); %#ok<AGROW>
                    packed_label{end + 1} = labels{k}; %#ok<AGROW>
                end
            end
            stack = [];
            for k = 1:numel(packed_x)
                while numel(stack) >= 2 && calphad.equilibrium.turn( ...
                        packed_x, packed_G, stack(end - 1), stack(end), k) <= 0
                    stack(end) = [];
                end
                stack(end + 1) = k; %#ok<AGROW>
            end
            hull.x = packed_x(stack);
            hull.G = packed_G(stack);
            hull.label = packed_label(stack);
            hull.tie = false(1, max(numel(stack) - 1, 0));
            for k = 1:numel(stack) - 1
                same = strcmp(hull.label{k}, hull.label{k + 1});
                span = hull.x(k + 1) - hull.x(k);
                interior = packed_x > hull.x(k) + 1e-12 & packed_x < hull.x(k + 1) - 1e-12;
                interior = interior & strcmp(packed_label, hull.label{k});
                hull.tie(k) = ~same || (span > 0 && any(interior));
            end
        end

        function fractions = lever_fractions(x_phases, x0)
        %LEVER_FRACTIONS Atom fractions on a binary tie-line.
        %   x_phases holds the phase compositions from left to right.
        %   Two compositions use the lever rule. One composition is a
        %   single phase. The fractions sum to 1.
            x_phases = double(x_phases(:));
            x0 = double(x0);
            if ~isscalar(x0) || ~isreal(x0)
                error('calphad:InvalidRecord', 'Overall composition must be a real scalar.');
            end
            if numel(x_phases) == 1
                fractions = 1;
                return
            end
            if numel(x_phases) ~= 2
                error('calphad:InvalidRecord', ...
                    'The binary lever rule takes one or two phase compositions.');
            end
            span = x_phases(2) - x_phases(1);
            if abs(span) <= 1e-15
                fractions = [0.5; 0.5];
                return
            end
            right = (x0 - x_phases(1)) / span;
            fractions = [1 - right; right];
        end

        function point = constitution_energy(database, phase, site_fractions, T)
        %CONSTITUTION_ENERGY Gibbs energy of one constitution, per formula unit and per atom.
        %   Reference, ideal mixing, excess, and the magnetic term are added.
        %   BCC uses p = 0.4 and antiferromagnetic factor -1. Fcc and cementite
        %   use p = 0.28 and factor -3, the values printed for those phases
        %   in the Gohring supplementary file. point.ok is false when a
        %   required end-member is outside its temperature pieces.
            if ischar(phase) || (isstring(phase) && isscalar(phase))
                phase = calphad.data_model.find_phase(database, phase);
            end
            y = calphad.equilibrium.as_columns(phase, site_fractions);
            point = calphad.equilibrium.empty_point(phase.name, y);
            [Gref, ref_ok] = calphad.equilibrium.reference_surface(database, phase, y, T);
            ideal = calphad.mixing.ideal_mixing(y, phase.site_ratios, T);
            excess = calphad.mixing.excess_G(database, phase, y, T);
            [Gmag, mag_ok] = calphad.equilibrium.magnetic_energy(database, phase, y, T);
            if ~ref_ok || ~ideal.ok || ~excess.ok || ~mag_ok
                return
            end
            [M, names, atoms] = calphad.equilibrium.formula_amounts(database, phase, y);
            if atoms <= 0
                return
            end
            point.ok = true;
            point.G_formula = Gref + ideal.G + excess.G + Gmag;
            point.G_atom = point.G_formula / atoms;
            point.M = M;
            point.elements = names;
            point.n_atoms = atoms;
            point.x = M / atoms;
        end

        function result = solve(database, conditions, phase_names, options)
        %SOLVE Minimized Gibbs energy at fixed T and elemental amounts.
        %   Two elements use the lower convex hull. More elements use the
        %   grid of constitutions and the Hillert amount/potential step.
        %   The method is not named equilibrium: in Octave a method with the
        %   class name is a constructor and drops a struct argument.
            if nargin < 4 || isempty(options)
                options = calphad.data_model.solver_options();
            end
            if nargin < 3 || isempty(phase_names)
                phase_names = {database.phases.name};
            end
            symbols = conditions.N.symbols;
            amounts = conditions.N.values(:);
            total = sum(amounts);
            if total <= 0
                error('calphad:InvalidRecord', 'Element amounts must sum to a positive number.');
            end
            x0 = amounts / total;
            if numel(symbols) == 2
                result = calphad.equilibrium.binary_equilibrium( ...
                    database, conditions, phase_names, symbols, x0, options);
            else
                result = calphad.equilibrium.general_equilibrium( ...
                    database, conditions, phase_names, symbols, x0, options);
            end
        end

        function diagram = map_binary(database, x_symbol, T_values, phase_names, options)
        %MAP_BINARY Phase boundaries of a binary from the hull at each temperature.
        %   Each tie-line records the two atom fractions of x_symbol. A
        %   boundary point is an end of a tie-line. No temperature is
        %   interpolated and no phase is added.
            if nargin < 5 || isempty(options)
                options = calphad.data_model.solver_options();
            end
            if nargin < 4
                phase_names = {database.phases.name};
            end
            T_values = double(T_values(:));
            diagram.element = upper(strtrim(char(x_symbol)));
            diagram.T = T_values;
            diagram.ties = struct('T', {}, 'x_left', {}, 'x_right', {}, ...
                'phase_left', {}, 'phase_right', {});
            for k = 1:numel(T_values)
                samples = calphad.equilibrium.collect_binary( ...
                    database, phase_names, diagram.element, T_values(k), options.grid_n);
                if isempty(samples)
                    continue
                end
                hull = calphad.equilibrium.binary_lower_hull( ...
                    [samples.x], [samples.G], {samples.phase});
                symbols = {database.elements.symbol};
                for edge = 1:numel(hull.tie)
                    if ~hull.tie(edge)
                        continue
                    end
                    left_y = calphad.equilibrium.nearest_y(samples, hull.label{edge}, hull.x(edge));
                    right_y = calphad.equilibrium.nearest_y(samples, hull.label{edge + 1}, hull.x(edge + 1));
                    [x_left, ~, x_right, ~] = calphad.equilibrium.refine_tie( ...
                        database, hull.label{edge}, left_y, hull.label{edge + 1}, right_y, ...
                        symbols, diagram.element, T_values(k), options);
                    if ~isfinite(x_left) || ~isfinite(x_right) || x_right < x_left
                        x_left = hull.x(edge);
                        x_right = hull.x(edge + 1);
                    end
                    diagram.ties(end + 1) = struct( ... %#ok<AGROW>
                        'T', T_values(k), ...
                        'x_left', x_left, ...
                        'x_right', x_right, ...
                        'phase_left', hull.label{edge}, ...
                        'phase_right', hull.label{edge + 1});
                end
            end
        end

        function found = binary_invariants(database, x_symbol, T_values, phase_names, options)
        %BINARY_INVARIANTS Eutectic, eutectoid, peritectic, and peritectoid isotherms.
        %   A binary three-phase equilibrium is one temperature: two tie-lines
        %   that share a phase meet the tie-line between the outer phases.
        %   The shared phase is the middle composition. Liquid stable above
        %   the isotherm is a eutectic. A solid stable above it is a
        %   eutectoid. A solid stable below it is a peritectic when one
        %   outer phase is liquid and a peritectoid when all three are
        %   solids. found(k).name is that kind and the three phase names in
        %   composition order. found(k).T is where the middle phase crosses
        %   the common tangent. found(k).x holds the three atom fractions.
            if nargin < 5 || isempty(options)
                options = calphad.data_model.solver_options();
            end
            if nargin < 4 || isempty(phase_names)
                phase_names = {database.phases.name};
            end
            T_values = sort(unique(double(T_values(:))).');
            found = calphad.equilibrium.empty_invariants();
            if numel(T_values) < 2
                return
            end
            x_symbol = upper(strtrim(char(x_symbol)));
            n = numel(T_values);
            ties = cell(1, n);
            for k = 1:n
                ties{k} = calphad.equilibrium.hull_ties( ...
                    database, x_symbol, T_values(k), phase_names, options);
            end
            items = {};
            for k = 1:n - 1
                items = [items, calphad.equilibrium.search_bracket( ... %#ok<AGROW>
                    database, x_symbol, phase_names, options, ...
                    T_values(k), T_values(k + 1), ties{k}, ties{k + 1}, 0)];
            end
            found = calphad.equilibrium.pack_invariants(items);
        end
    end

    methods (Static, Access = private)
        function value = turn(x, G, i, j, k)
            value = (x(j) - x(i)) * (G(k) - G(j)) - (G(j) - G(i)) * (x(k) - x(j));
        end

        function point = empty_point(name, y)
            point.ok = false;
            point.phase = name;
            point.y = y;
            point.G_formula = NaN;
            point.G_atom = NaN;
            point.M = [];
            point.elements = {};
            point.n_atoms = NaN;
            point.x = [];
        end

        function y = as_columns(phase, site_fractions)
            if isnumeric(site_fractions)
                site_fractions = {site_fractions};
            end
            y = cell(1, numel(phase.constituents));
            for s = 1:numel(phase.constituents)
                column = double(site_fractions{s}(:));
                if numel(column) ~= numel(phase.constituents{s})
                    error('calphad:InvalidSiteFraction', ...
                        'Phase %s sublattice %d has %d constituents.', ...
                        phase.name, s, numel(phase.constituents{s}));
                end
                y{s} = column;
            end
        end

        function [G, ok] = reference_surface(database, phase, y, T)
            counts = zeros(1, numel(phase.constituents));
            for s = 1:numel(counts)
                counts(s) = numel(phase.constituents{s});
            end
            total = prod(counts);
            G = 0;
            ok = true;
            found = false;
            for linear = 0:total - 1
                names = cell(1, numel(counts));
                weight = 1;
                remainder = linear;
                for s = 1:numel(counts)
                    index = mod(remainder, counts(s)) + 1;
                    remainder = floor(remainder / counts(s));
                    names{s} = phase.constituents{s}{index};
                    weight = weight * y{s}(index);
                end
                if weight == 0
                    continue
                end
                constituents = cell(1, numel(names));
                for s = 1:numel(names)
                    constituents{s} = names(s);
                end
                try
                    [value, this_ok] = calphad.gibbs.endmember_G( ...
                        database, phase.name, constituents, T);
                catch err
                    if strcmp(err.identifier, 'calphad:NotFound')
                        ok = false;
                        G = NaN;
                        return
                    end
                    rethrow(err);
                end
                if ~this_ok
                    ok = false;
                    G = NaN;
                    return
                end
                G = G + weight * value;
                found = true;
            end
            ok = found;
            if ~ok
                G = NaN;
            end
        end

        function [Gmag, ok] = magnetic_energy(database, phase, y, T)
            Gmag = 0;
            ok = true;
            if strcmp(phase.name, 'BCC_A2')
                mag = calphad.magnetic.bcc_gibbs(database, phase, y, T);
            elseif strcmp(phase.name, 'FCC_A1') || strcmp(phase.name, 'CEMENTITE_D011')
                mag = calphad.magnetic.phase_gibbs(database, phase, y, T, 0.28, -3);
            else
                return
            end
            ok = mag.ok;
            if ok
                Gmag = mag.G;
            end
        end

        function [M, names, atoms] = formula_amounts(database, phase, y)
            names = {database.elements.symbol};
            M = zeros(numel(names), 1);
            for s = 1:numel(phase.constituents)
                for i = 1:numel(phase.constituents{s})
                    species = calphad.data_model.find_species(database, phase.constituents{s}{i});
                    counts = species.element_counts;
                    for e = 1:numel(counts.symbols)
                        slot = find(strcmp(names, counts.symbols{e}), 1);
                        if ~isempty(slot)
                            M(slot) = M(slot) + phase.site_ratios(s) * y{s}(i) * counts.values(e);
                        end
                    end
                end
            end
            atoms = sum(M);
        end

        function samples = collect_binary(database, phase_names, x_symbol, T, grid_n)
            samples = struct('x', {}, 'G', {}, 'phase', {}, 'y', {}, 'M', {}, 'n_atoms', {}, 'G_formula', {});
            x_symbol = upper(strtrim(char(x_symbol)));
            for p = 1:numel(phase_names)
                phase = calphad.data_model.find_phase(database, phase_names{p});
                grids = calphad.equilibrium.phase_grids(phase, grid_n);
                for g = 1:numel(grids)
                    point = calphad.equilibrium.constitution_energy(database, phase, grids{g}, T);
                    if ~point.ok
                        continue
                    end
                    slot = find(strcmp(point.elements, x_symbol), 1);
                    if isempty(slot)
                        continue
                    end
                    samples(end + 1) = struct( ... %#ok<AGROW>
                        'x', point.x(slot), ...
                        'G', point.G_atom, ...
                        'phase', phase.name, ...
                        'y', {point.y}, ...
                        'M', point.M, ...
                        'n_atoms', point.n_atoms, ...
                        'G_formula', point.G_formula);
                end
            end
        end

        function grids = phase_grids(phase, grid_n)
            mixing = [];
            for s = 1:numel(phase.constituents)
                if numel(phase.constituents{s}) > 1
                    mixing(end + 1) = s; %#ok<AGROW>
                end
            end
            if isempty(mixing)
                grids = {calphad.equilibrium.pure_y(phase)};
                return
            end
            if numel(mixing) == 1 && numel(phase.constituents{mixing}) == 2
                if grid_n < 2
                    grid_n = 2;
                end
                fraction = linspace(0, 1, grid_n);
                grids = cell(1, grid_n);
                for k = 1:grid_n
                    y = calphad.equilibrium.pure_y(phase);
                    y{mixing} = [fraction(k); 1 - fraction(k)];
                    grids{k} = y;
                end
                return
            end
            grids = calphad.equilibrium.simplex_grids(phase, min(grid_n, 21));
        end

        function y = pure_y(phase)
            y = cell(1, numel(phase.constituents));
            for s = 1:numel(phase.constituents)
                column = zeros(numel(phase.constituents{s}), 1);
                column(1) = 1;
                y{s} = column;
            end
        end

        function grids = simplex_grids(phase, grid_n)
            if grid_n < 2
                grid_n = 2;
            end
            mixing = [];
            for s = 1:numel(phase.constituents)
                if numel(phase.constituents{s}) > 1
                    mixing(end + 1) = s; %#ok<AGROW>
                end
            end
            site = mixing(1);
            n = numel(phase.constituents{site});
            coords = calphad.equilibrium.simplex_coordinates(n, grid_n);
            grids = cell(1, size(coords, 2));
            for k = 1:size(coords, 2)
                y = calphad.equilibrium.pure_y(phase);
                y{site} = coords(:, k);
                grids{k} = y;
            end
        end

        function coords = simplex_coordinates(n, grid_n)
            if n == 1
                coords = 1;
                return
            end
            step = 1 / (grid_n - 1);
            ticks = 0:step:1;
            if n == 2
                coords = [ticks; 1 - ticks];
                return
            end
            coords = calphad.equilibrium.fill_simplex(n, ticks);
        end

        function coords = fill_simplex(n, ticks)
            coords = zeros(n, 0);
            coords = calphad.equilibrium.fill_one(coords, [], n, ticks);
        end

        function coords = fill_one(coords, prefix, n, ticks)
            if numel(prefix) == n - 1
                last = 1 - sum(prefix);
                if last >= -1e-12
                    column = [prefix(:); max(last, 0)];
                    column = column / sum(column);
                    coords(:, end + 1) = column; %#ok<AGROW>
                end
                return
            end
            for value = ticks
                if sum(prefix) + value <= 1 + 1e-12
                    coords = calphad.equilibrium.fill_one(coords, [prefix, value], n, ticks);
                end
            end
        end

        function result = binary_equilibrium(database, conditions, phase_names, symbols, x0, options)
            x_symbol = symbols{2};
            samples = calphad.equilibrium.collect_binary( ...
                database, phase_names, x_symbol, conditions.T, options.grid_n);
            result = calphad.equilibrium.empty_result(conditions, symbols);
            if isempty(samples)
                return
            end
            hull = calphad.equilibrium.binary_lower_hull([samples.x], [samples.G], {samples.phase});
            x_target = x0(2);
            if x_target < hull.x(1) - 1e-8 || x_target > hull.x(end) + 1e-8
                return
            end
            if numel(hull.x) == 1
                y = calphad.equilibrium.nearest_y(samples, hull.label{1}, hull.x(1));
                point = calphad.equilibrium.constitution_energy( ...
                    database, hull.label{1}, y, conditions.T);
                if ~point.ok
                    return
                end
                phases = calphad.equilibrium.phase_entry(point, 1);
                mu = calphad.equilibrium.potentials_from_slope( ...
                    point, symbols, x_symbol, database, conditions.T);
                result = calphad.equilibrium.pack_result( ...
                    conditions, symbols, phases, mu, true, options);
                return
            end
            edge = find(hull.x(1:end - 1) <= x_target + 1e-12 & hull.x(2:end) >= x_target - 1e-12, 1);
            if isempty(edge)
                edge = 1;
            end
            use_tie = hull.tie(edge) && abs(hull.x(edge + 1) - hull.x(edge)) > 1e-12;
            if ~use_tie
                phase = calphad.data_model.find_phase(database, hull.label{edge});
                y = calphad.equilibrium.composition_to_y(phase, symbols, x0);
                if isempty(y)
                    y = calphad.equilibrium.nearest_y(samples, hull.label{edge}, x_target);
                end
                point = calphad.equilibrium.constitution_energy(database, phase, y, conditions.T);
                if ~point.ok
                    return
                end
                phases = calphad.equilibrium.phase_entry(point, 1);
                mu = calphad.equilibrium.potentials_from_slope(point, symbols, x_symbol, database, conditions.T);
            else
                left = calphad.equilibrium.nearest_y(samples, hull.label{edge}, hull.x(edge));
                right = calphad.equilibrium.nearest_y(samples, hull.label{edge + 1}, hull.x(edge + 1));
                [left_x, left_y, right_x, right_y] = calphad.equilibrium.refine_tie( ...
                    database, hull.label{edge}, left, hull.label{edge + 1}, right, ...
                    symbols, x_symbol, conditions.T, options);
                fractions = calphad.equilibrium.lever_fractions([left_x, right_x], x_target);
                first = calphad.equilibrium.constitution_energy( ...
                    database, hull.label{edge}, left_y, conditions.T);
                second = calphad.equilibrium.constitution_energy( ...
                    database, hull.label{edge + 1}, right_y, conditions.T);
                if ~first.ok || ~second.ok
                    return
                end
                phases = [ ...
                    calphad.equilibrium.phase_entry(first, fractions(1))
                    calphad.equilibrium.phase_entry(second, fractions(2))];
                slope = 0;
                if abs(right_x - left_x) > 1e-12
                    slope = (second.G_atom - first.G_atom) / (right_x - left_x);
                end
                mu = calphad.equilibrium.mu_from_slope(symbols, x_symbol, first.G_atom, left_x, slope);
            end
            result = calphad.equilibrium.pack_result(conditions, symbols, phases, mu, true, options);
        end

        function mu = potentials_from_slope(point, symbols, x_symbol, database, T)
            phase = calphad.data_model.find_phase(database, point.phase);
            x_aligned = calphad.equilibrium.aligned_x(point, symbols);
            slot = find(strcmp(symbols, x_symbol), 1);
            x = x_aligned(slot);
            step = 1e-4;
            plus = min(1, x + step);
            minus = max(0, x - step);
            yp = calphad.equilibrium.composition_to_y(phase, symbols, calphad.equilibrium.replace_fraction(x_aligned, slot, plus));
            ym = calphad.equilibrium.composition_to_y(phase, symbols, calphad.equilibrium.replace_fraction(x_aligned, slot, minus));
            slope = 0;
            if ~isempty(yp) && ~isempty(ym) && plus > minus
                gp = calphad.equilibrium.constitution_energy(database, phase, yp, T);
                gm = calphad.equilibrium.constitution_energy(database, phase, ym, T);
                if gp.ok && gm.ok
                    slope = (gp.G_atom - gm.G_atom) / (plus - minus);
                end
            end
            mu = calphad.equilibrium.mu_from_slope(symbols, x_symbol, point.G_atom, x, slope);
        end

        function values = replace_fraction(x, slot, value)
            values = x;
            rest = 1 - value;
            others = setdiff(1:numel(x), slot);
            scale = sum(x(others));
            values(slot) = value;
            if scale <= 0
                if ~isempty(others)
                    values(others) = rest / numel(others);
                end
            else
                values(others) = x(others) / scale * rest;
            end
        end

        function mu = mu_from_slope(symbols, x_symbol, G, x, slope)
            mu = zeros(numel(symbols), 1);
            slot = find(strcmp(symbols, x_symbol), 1);
            other = 3 - slot;
            if slot == 2
                mu(1) = G - x * slope;
                mu(2) = G + (1 - x) * slope;
            else
                mu(slot) = G + (1 - x) * slope;
                mu(other) = G - x * slope;
            end
        end

        function [left_x, left_y, right_x, right_y] = refine_tie( ...
                database, left_name, left_y, right_name, right_y, symbols, x_symbol, T, options)
            left = calphad.data_model.find_phase(database, left_name);
            right = calphad.data_model.find_phase(database, right_name);
            left_x = calphad.equilibrium.y_to_x(database, left, left_y, x_symbol, T);
            right_x = calphad.equilibrium.y_to_x(database, right, right_y, x_symbol, T);
            left_movable = calphad.equilibrium.binary_movable(left);
            right_movable = calphad.equilibrium.binary_movable(right);
            if ~left_movable && ~right_movable
                return
            end
            if xor(left_movable, right_movable)
                if left_movable
                    right_point = calphad.equilibrium.constitution_energy(database, right, right_y, T);
                    [left_x, left_y] = calphad.equilibrium.refine_one( ...
                        database, left, left_x, symbols, x_symbol, right_x, right_point.G_atom, T, options);
                else
                    left_point = calphad.equilibrium.constitution_energy(database, left, left_y, T);
                    [right_x, right_y] = calphad.equilibrium.refine_one( ...
                        database, right, right_x, symbols, x_symbol, left_x, left_point.G_atom, T, options);
                end
                return
            end
            for iter = 1:min(8, options.max_iter)
                [s1, g1] = calphad.equilibrium.slope_at(database, left, symbols, x_symbol, left_x, T);
                [s2, g2] = calphad.equilibrium.slope_at(database, right, symbols, x_symbol, right_x, T);
                if ~isfinite(s1) || ~isfinite(s2)
                    break
                end
                mismatch = [s1 - s2; (g1 - left_x * s1) - (g2 - right_x * s2)];
                if norm(mismatch) < options.tol_mu
                    break
                end
                step = 1e-4;
                [s1p, g1p] = calphad.equilibrium.slope_at(database, left, symbols, x_symbol, left_x + step, T);
                [s2p, g2p] = calphad.equilibrium.slope_at(database, right, symbols, x_symbol, right_x + step, T);
                J = zeros(2, 2);
                J(1, 1) = ((s1p - s2) - (s1 - s2)) / step;
                J(2, 1) = (((g1p - (left_x + step) * s1p) - (g2 - right_x * s2)) - mismatch(2)) / step;
                [s1r, g1r] = calphad.equilibrium.slope_at(database, left, symbols, x_symbol, left_x, T);
                [s2r, g2r] = calphad.equilibrium.slope_at(database, right, symbols, x_symbol, right_x + step, T);
                J(1, 2) = ((s1r - s2r) - (s1 - s2)) / step;
                J(2, 2) = (((g1 - left_x * s1) - (g2r - (right_x + step) * s2r)) - mismatch(2)) / step;
                if rcond(J) < 1e-12
                    break
                end
                delta = -J \ mismatch;
                scale = 1;
                while scale > 1e-3
                    trial_left = min(1, max(0, left_x + scale * delta(1)));
                    trial_right = min(1, max(0, right_x + scale * delta(2)));
                    yl = calphad.equilibrium.x_value_to_y(left, symbols, x_symbol, trial_left);
                    yr = calphad.equilibrium.x_value_to_y(right, symbols, x_symbol, trial_right);
                    if ~isempty(yl) && ~isempty(yr) && trial_right > trial_left
                        left_x = trial_left;
                        right_x = trial_right;
                        left_y = yl;
                        right_y = yr;
                        break
                    end
                    scale = scale / 2;
                end
            end
        end

        function [x_var, y_var] = refine_one(database, phase, x_var, symbols, x_symbol, x_fixed, g_fixed, T, options)
        %REFINE_ONE Move one solution composition onto the tangent through a fixed phase.
            y_var = calphad.equilibrium.x_value_to_y(phase, symbols, x_symbol, x_var);
            if isempty(y_var) || ~isfinite(g_fixed)
                return
            end
            for iter = 1:min(8, options.max_iter)
                [slope, G] = calphad.equilibrium.slope_at(database, phase, symbols, x_symbol, x_var, T);
                if ~isfinite(slope)
                    break
                end
                residual = G + slope * (x_fixed - x_var) - g_fixed;
                if abs(residual) < options.tol_mu
                    break
                end
                step = 1e-4;
                [slope_p, G_p] = calphad.equilibrium.slope_at( ...
                    database, phase, symbols, x_symbol, x_var + step, T);
                if ~isfinite(slope_p)
                    break
                end
                residual_p = G_p + slope_p * (x_fixed - (x_var + step)) - g_fixed;
                derivative = (residual_p - residual) / step;
                if ~isfinite(derivative) || abs(derivative) < 1e-8
                    break
                end
                delta = -residual / derivative;
                scale = 1;
                while scale > 1e-3
                    trial = min(1, max(0, x_var + scale * delta));
                    y_trial = calphad.equilibrium.x_value_to_y(phase, symbols, x_symbol, trial);
                    if ~isempty(y_trial) && abs(trial - x_fixed) > 1e-8
                        x_var = trial;
                        y_var = y_trial;
                        break
                    end
                    scale = scale / 2;
                end
            end
        end

        function [slope, G] = slope_at(database, phase, symbols, x_symbol, x, T)
            y = calphad.equilibrium.x_value_to_y(phase, symbols, x_symbol, x);
            slope = NaN;
            G = NaN;
            if isempty(y)
                return
            end
            point = calphad.equilibrium.constitution_energy(database, phase, y, T);
            if ~point.ok
                return
            end
            G = point.G_atom;
            step = 1e-4;
            yp = calphad.equilibrium.x_value_to_y(phase, symbols, x_symbol, min(1, x + step));
            ym = calphad.equilibrium.x_value_to_y(phase, symbols, x_symbol, max(0, x - step));
            if isempty(yp) || isempty(ym)
                return
            end
            gp = calphad.equilibrium.constitution_energy(database, phase, yp, T);
            gm = calphad.equilibrium.constitution_energy(database, phase, ym, T);
            if gp.ok && gm.ok
                slope = (gp.G_atom - gm.G_atom) / (min(1, x + step) - max(0, x - step));
            end
        end

        function value = y_to_x(database, phase, y, x_symbol, T)
            point = calphad.equilibrium.constitution_energy(database, phase, y, T);
            slot = find(strcmp(point.elements, x_symbol), 1);
            value = point.x(slot);
        end

        function y = nearest_y(samples, phase_name, x)
            best = inf;
            y = {};
            for k = 1:numel(samples)
                if strcmp(samples(k).phase, phase_name) && abs(samples(k).x - x) < best
                    best = abs(samples(k).x - x);
                    y = samples(k).y;
                end
            end
        end

        function y = composition_to_y(phase, symbols, x)
            y = calphad.equilibrium.x_value_to_y(phase, symbols, symbols{end}, x(end));
            if isempty(y)
                return
            end
            % composition_to_y is used for a full composition vector. The
            % binary helper above only sets the last-element fraction when
            % the phase is a substitutional or interstitial binary.
        end

        function y = x_value_to_y(phase, symbols, x_symbol, x_value)
            y = [];
            if x_value < -1e-10 || x_value > 1 + 1e-10
                return
            end
            x_value = min(1, max(0, x_value));
            mixing = [];
            for s = 1:numel(phase.constituents)
                if numel(phase.constituents{s}) > 1
                    mixing(end + 1) = s; %#ok<AGROW>
                end
            end
            if numel(mixing) ~= 1 || numel(phase.constituents{mixing}) ~= 2
                if isempty(mixing)
                    y = calphad.equilibrium.pure_y(phase);
                end
                return
            end
            names = phase.constituents{mixing};
            y = calphad.equilibrium.pure_y(phase);
            % (A,B) or (A,B)(Va): the atom fraction is the site fraction.
            % A vacancy spectator adds no atoms. (Fe)(C,Va) is the other
            % case, handled below, because the metal sublattice is not Va.
            if numel(phase.constituents) == 1 || calphad.equilibrium.vacancy_spectators(phase, mixing)
                slot = find(strcmp(names, x_symbol), 1);
                if isempty(slot)
                    y = [];
                    return
                end
                column = zeros(2, 1);
                column(slot) = x_value;
                column(3 - slot) = 1 - x_value;
                y{mixing} = column;
                return
            end
            % Interstitial (metal)(C,VA): x = a_i y_i / (a_metal + a_i y_i).
            carbon = find(strcmp(names, x_symbol), 1);
            if isempty(carbon)
                return
            end
            metal_sites = 0;
            for s = 1:numel(phase.constituents)
                if s == mixing
                    continue
                end
                metal_sites = metal_sites + phase.site_ratios(s);
            end
            interstitial = phase.site_ratios(mixing);
            if x_value >= 1
                y_carbon = 1;
            else
                y_carbon = x_value * metal_sites / (interstitial * (1 - x_value));
            end
            if y_carbon < -1e-10 || y_carbon > 1 + 1e-8
                y = [];
                return
            end
            y_carbon = min(1, max(0, y_carbon));
            column = zeros(2, 1);
            column(carbon) = y_carbon;
            column(3 - carbon) = 1 - y_carbon;
            y{mixing} = column;
        end

        function flag = vacancy_spectators(phase, mixing)
        %VACANCY_SPECTATORS True when every other sublattice is only Va.
        %   (Ag,Cu)(Va) is substitutional. (Fe)(C,Va) is not: Fe is the
        %   spectator, and carbon is the interstitial.
            flag = true;
            for s = 1:numel(phase.constituents)
                if s == mixing
                    continue
                end
                for i = 1:numel(phase.constituents{s})
                    if ~strcmp(phase.constituents{s}{i}, 'VA')
                        flag = false;
                        return
                    end
                end
            end
        end

        function entry = phase_entry(point, atom_fraction)
            entry.phase = point.phase;
            entry.atom_fraction = atom_fraction;
            entry.amount = atom_fraction / point.n_atoms;
            entry.y = point.y;
            entry.x = point.x;
            entry.elements = point.elements;
            entry.G_atom = point.G_atom;
            entry.G_formula = point.G_formula;
            entry.M = point.M;
            entry.n_atoms = point.n_atoms;
        end

        function flag = binary_movable(phase)
            mixing = 0;
            count = 0;
            for s = 1:numel(phase.constituents)
                if numel(phase.constituents{s}) > 1
                    mixing = mixing + 1;
                    count = numel(phase.constituents{s});
                end
            end
            flag = mixing == 1 && count == 2;
        end

        function result = empty_result(conditions, symbols)
            result.T = conditions.T;
            result.P = conditions.P;
            result.converged = false;
            result.phases = struct('phase', {}, 'atom_fraction', {}, 'amount', {}, ...
                'y', {}, 'x', {}, 'elements', {}, 'G_atom', {}, 'G_formula', {}, ...
                'M', {}, 'n_atoms', {});
            result.elements = symbols;
            result.chemical_potentials = nan(numel(symbols), 1);
            result.activities_ser = nan(numel(symbols), 1);
            result.activities_raoult = nan(numel(symbols), 1);
            result.total_G = NaN;
            result.mass_residual = NaN;
        end

        function result = pack_result(conditions, symbols, phases, mu, converged, options)
            result = calphad.equilibrium.empty_result(conditions, symbols);
            kept = phases;
            phases = result.phases;
            nonnegative = true;
            for k = 1:numel(kept)
                if kept(k).atom_fraction < -1e-8
                    nonnegative = false;
                end
                if kept(k).atom_fraction > 1e-10
                    phases(end + 1) = kept(k); %#ok<AGROW>
                end
            end
            result.phases = phases;
            result.chemical_potentials = mu;
            result.total_G = 0;
            predicted = zeros(numel(symbols), 1);
            for k = 1:numel(phases)
                result.total_G = result.total_G + phases(k).atom_fraction * phases(k).G_atom;
                predicted = predicted + phases(k).atom_fraction * calphad.equilibrium.aligned_composition(phases(k), symbols);
            end
            target = conditions.N.values(:) / sum(conditions.N.values);
            result.mass_residual = norm(predicted - target);
            result.converged = converged && result.mass_residual <= options.tol_mass && nonnegative;
            R = calphad.data_model.R;
            for i = 1:numel(symbols)
                result.activities_ser(i) = exp(mu(i) / (R * conditions.T));
                result.activities_raoult(i) = result.activities_ser(i);
            end
        end

        function x = aligned_composition(phase, symbols)
            x = zeros(numel(symbols), 1);
            if isfield(phase, 'elements') && ~isempty(phase.elements)
                names = phase.elements;
            else
                x = phase.x(:);
                return
            end
            for i = 1:numel(symbols)
                slot = find(strcmp(names, symbols{i}), 1);
                if ~isempty(slot)
                    x(i) = phase.x(slot);
                end
            end
        end

        function result = general_equilibrium(database, conditions, phase_names, symbols, x0, options)
            result = calphad.equilibrium.empty_result(conditions, symbols);
            grid_n = min(options.grid_n, 11);
            candidates = calphad.equilibrium.general_candidates( ...
                database, phase_names, symbols, conditions.T, grid_n, x0);
            if isempty(candidates)
                return
            end
            [~, order] = sort([candidates.G]);
            candidates = candidates(order);
            [choice, mu] = calphad.equilibrium.choose_combination(candidates, x0);
            if isempty(choice)
                return
            end
            if numel(choice) == 1
                phase = calphad.data_model.find_phase(database, choice(1).phase);
                derivative_mu = calphad.equilibrium.substitutional_potentials( ...
                    database, phase, choice(1).y, symbols, conditions.T);
                if all(isfinite(derivative_mu))
                    mu = derivative_mu;
                end
            end
            original = choice;
            for iter = 1:min(6, options.max_iter)
                for k = 1:numel(choice)
                    phase = calphad.data_model.find_phase(database, choice(k).phase);
                    y = calphad.equilibrium.hillert_constitution( ...
                        database, phase, choice(k).y, symbols, mu, conditions.T);
                    point = calphad.equilibrium.constitution_energy(database, phase, y, conditions.T);
                    if point.ok
                        choice(k).y = y;
                        choice(k).x = calphad.equilibrium.aligned_x(point, symbols);
                        choice(k).G = point.G_atom;
                        choice(k).G_formula = point.G_formula;
                        choice(k).M = point.M;
                        choice(k).n_atoms = point.n_atoms;
                    end
                end
                [fractions, mu_new, balanced] = calphad.equilibrium.balance_choice(choice, x0);
                if ~balanced
                    choice = original;
                    break
                end
                for k = 1:numel(choice)
                    choice(k).atom_fraction = fractions(k);
                end
                if numel(choice) < numel(symbols)
                    break
                end
                if norm(mu_new - mu) < options.tol_mu
                    mu = mu_new;
                    break
                end
                mu = mu_new;
            end
            phases = struct('phase', {}, 'atom_fraction', {}, 'amount', {}, ...
                'y', {}, 'x', {}, 'elements', {}, 'G_atom', {}, 'G_formula', {}, ...
                'M', {}, 'n_atoms', {});
            for k = 1:numel(choice)
                if choice(k).atom_fraction <= 1e-12
                    continue
                end
                entry.phase = choice(k).phase;
                entry.atom_fraction = choice(k).atom_fraction;
                entry.amount = choice(k).atom_fraction / choice(k).n_atoms;
                entry.y = choice(k).y;
                entry.x = choice(k).x;
                entry.elements = symbols;
                entry.G_atom = choice(k).G;
                entry.G_formula = choice(k).G_formula;
                entry.M = choice(k).M;
                entry.n_atoms = choice(k).n_atoms;
                phases(end + 1) = entry; %#ok<AGROW>
            end
            if numel(phases) == 1
                phase = calphad.data_model.find_phase(database, phases(1).phase);
                derivative_mu = calphad.equilibrium.substitutional_potentials( ...
                    database, phase, phases(1).y, symbols, conditions.T);
                if all(isfinite(derivative_mu))
                    mu = derivative_mu;
                end
            end
            result = calphad.equilibrium.pack_result(conditions, symbols, phases, mu, true, options);
        end

        function candidates = general_candidates(database, phase_names, symbols, T, grid_n, x0)
            candidates = struct('phase', {}, 'y', {}, 'x', {}, 'G', {}, 'G_formula', {}, 'M', {}, 'n_atoms', {});
            for p = 1:numel(phase_names)
                phase = calphad.data_model.find_phase(database, phase_names{p});
                grids = calphad.equilibrium.phase_grids(phase, grid_n);
                projected = calphad.equilibrium.project_substitutional(phase, symbols, x0);
                if ~isempty(projected)
                    grids{end + 1} = projected;
                end
                for g = 1:numel(grids)
                    point = calphad.equilibrium.constitution_energy(database, phase, grids{g}, T);
                    if ~point.ok
                        continue
                    end
                    item.phase = phase.name;
                    item.y = point.y;
                    item.x = calphad.equilibrium.aligned_x(point, symbols);
                    item.G = point.G_atom;
                    item.G_formula = point.G_formula;
                    item.M = point.M;
                    item.n_atoms = point.n_atoms;
                    candidates(end + 1) = item; %#ok<AGROW>
                end
            end
        end

        function y = project_substitutional(phase, symbols, x0)
            y = [];
            if numel(phase.constituents) ~= 1
                return
            end
            names = phase.constituents{1};
            if numel(names) ~= numel(symbols)
                return
            end
            column = zeros(numel(names), 1);
            for i = 1:numel(symbols)
                slot = find(strcmp(names, symbols{i}), 1);
                if isempty(slot)
                    return
                end
                column(slot) = x0(i);
            end
            y = {column};
        end

        function x = aligned_x(point, symbols)
            x = zeros(numel(symbols), 1);
            for i = 1:numel(symbols)
                slot = find(strcmp(point.elements, symbols{i}), 1);
                if ~isempty(slot)
                    x(i) = point.x(slot);
                end
            end
        end

        function [choice, mu] = choose_combination(candidates, x0)
            choice = [];
            mu = [];
            best = inf;
            n = numel(candidates);
            c = numel(x0);
            sets = calphad.equilibrium.candidate_sets(n, c);
            for s = 1:numel(sets)
                index = sets{s};
                [fractions, plane, ok, energy] = calphad.equilibrium.fit_set(candidates, index, x0);
                if ok && energy < best
                    best = energy;
                    choice = candidates(index);
                    for k = 1:numel(index)
                        choice(k).atom_fraction = fractions(k);
                    end
                    mu = plane;
                end
            end
        end

        function sets = candidate_sets(n, components)
            sets = {};
            order = 1:n;
            sets{end + 1} = num2cell(order);
            % singles are stored as a cell of scalars below; rebuild cleanly.
            sets = {};
            for k = 1:n
                sets{end + 1} = k; %#ok<AGROW>
            end
            pool = n;
            if components >= 2
                limit = min(n, 20);
                for i = 1:limit
                    for j = i + 1:limit
                        sets{end + 1} = [i, j]; %#ok<AGROW>
                    end
                end
            end
            if components >= 3
                limit = min(n, 10);
                for i = 1:limit
                    for j = i + 1:limit
                        for k = j + 1:limit
                            sets{end + 1} = [i, j, k]; %#ok<AGROW>
                        end
                    end
                end
            end
            if components >= 4
                limit = min(n, 8);
                for i = 1:limit
                    for j = i + 1:limit
                        for k = j + 1:limit
                            for m = k + 1:limit
                                sets{end + 1} = [i, j, k, m]; %#ok<AGROW>
                            end
                        end
                    end
                end
            end
            if pool < 0
                sets = {};
            end
        end

        function [fractions, mu, ok, energy] = fit_set(candidates, index, x0)
            k = numel(index);
            c = numel(x0);
            A = zeros(c, k);
            g = zeros(k, 1);
            for column = 1:k
                A(:, column) = candidates(index(column)).x;
                g(column) = candidates(index(column)).G;
            end
            [fractions, ok] = calphad.equilibrium.solve_amounts(A, x0);
            energy = inf;
            mu = zeros(c, 1);
            if ~ok
                return
            end
            energy = fractions' * g;
            if k == 1
                mu = calphad.equilibrium.mu_of_candidate(candidates(index), x0);
                return
            end
            plane = [A(1:c - 1, :); ones(1, k)];
            if size(plane, 1) ~= size(plane, 2) || rcond(plane) < 1e-10
                mu = calphad.equilibrium.mu_of_candidate(candidates(index(1)), x0);
                return
            end
            % G = x' mu, with sum x = 1, is fit by least squares when k > c.
            coeff = A' \ g;
            mu = coeff;
        end

        function mu = mu_of_candidate(candidate, x0)
            c = numel(x0);
            mu = zeros(c, 1);
            G = candidate.G;
            x = candidate.x;
            if c == 1
                mu = G;
                return
            end
            % Ideal or general substitutional: finite difference is applied
            % by the caller when a database is available. Here the common
            % value G = x'mu with a pure reference of 0 uses mu_i = G when
            % the composition is a vertex, and otherwise splits G by mole
            % fraction only as a start. The Hillert step replaces it.
            mu(:) = G;
        end

        function [fractions, ok] = solve_amounts(A, x0)
            k = size(A, 2);
            c = numel(x0);
            if k == 1
                fractions = 1;
                ok = norm(A(:, 1) - x0) <= 1e-6;
                return
            end
            rows = [A(1:c - 1, :); ones(1, k)];
            rhs = [x0(1:c - 1); 1];
            if size(rows, 1) == size(rows, 2) && rcond(rows) < 1e-10
                fractions = [];
                ok = false;
                return
            end
            fractions = rows \ rhs;
            if norm(rows * fractions - rhs) > 1e-6
                fractions = [];
                ok = false;
                return
            end
            ok = all(fractions >= -1e-8) && abs(sum(fractions) - 1) <= 1e-6;
            fractions(fractions < 0) = 0;
            fractions = fractions / sum(fractions);
        end

        function [fractions, mu, ok] = balance_choice(choice, x0)
            A = zeros(numel(x0), numel(choice));
            g = zeros(numel(choice), 1);
            for k = 1:numel(choice)
                A(:, k) = choice(k).x;
                g(k) = choice(k).G;
            end
            [fractions, ok] = calphad.equilibrium.solve_amounts(A, x0);
            if ~ok
                mu = zeros(numel(x0), 1);
                return
            end
            mu = A' \ g;
        end

        function y = hillert_constitution(database, phase, y, symbols, mu, T)
            if numel(phase.constituents) ~= 1 || numel(phase.constituents{1}) < 2
                return
            end
            names = phase.constituents{1};
            independent = numel(names) - 1;
            current = y{1}(1:independent);
            for step = 1:6
                [value, grad, hessian, ok] = calphad.equilibrium.lagrangian_derivatives( ...
                    database, phase, names, current, symbols, mu, T);
                if ~ok || rcond(hessian) < 1e-10
                    break
                end
                delta = -hessian \ grad;
                scale = 1;
                accepted = current;
                while scale >= 1 / 64
                    trial = current + scale * delta;
                    if all(trial >= 0) && sum(trial) <= 1
                        [trial_value, ~, ~, trial_ok] = calphad.equilibrium.lagrangian_derivatives( ...
                            database, phase, names, trial, symbols, mu, T);
                        if trial_ok && trial_value <= value + 1e-6
                            accepted = trial;
                            break
                        end
                    end
                    scale = scale / 2;
                end
                if norm(accepted - current) < 1e-10
                    current = accepted;
                    break
                end
                current = accepted;
            end
            column = zeros(numel(names), 1);
            column(1:independent) = current;
            column(end) = 1 - sum(current);
            y = {column};
        end

        function [value, grad, hessian, ok] = lagrangian_derivatives( ...
                database, phase, names, independent, symbols, mu, T)
            column = zeros(numel(names), 1);
            column(1:numel(independent)) = independent;
            column(end) = 1 - sum(independent);
            point = calphad.equilibrium.constitution_energy(database, phase, {column}, T);
            ok = point.ok && abs(column(end)) >= 0;
            value = NaN;
            n = numel(independent);
            grad = zeros(n, 1);
            hessian = eye(n);
            if ~ok
                return
            end
            aligned = calphad.equilibrium.aligned_x(point, symbols);
            value = point.G_atom - aligned' * mu;
            step = 1e-5;
            for i = 1:n
                trial = independent;
                trial(i) = trial(i) + step;
                if sum(trial) > 1
                    grad(i) = 0;
                    continue
                end
                [plus, ~, ~, plus_ok] = calphad.equilibrium.lagrangian_scalar( ...
                    database, phase, names, trial, symbols, mu, T);
                trial(i) = independent(i) - step;
                [minus, ~, ~, minus_ok] = calphad.equilibrium.lagrangian_scalar( ...
                    database, phase, names, trial, symbols, mu, T);
                if plus_ok && minus_ok
                    grad(i) = (plus - minus) / (2 * step);
                end
            end
            for i = 1:n
                for j = i:n
                    hessian(i, j) = calphad.equilibrium.second_difference( ...
                        database, phase, names, independent, symbols, mu, T, i, j, step, value);
                    hessian(j, i) = hessian(i, j);
                end
            end
        end

        function [value, grad, hessian, ok] = lagrangian_scalar( ...
                database, phase, names, independent, symbols, mu, T)
            [value, grad, hessian, ok] = deal(NaN, [], [], false);
            if any(independent < -1e-12) || sum(independent) > 1 + 1e-12
                return
            end
            column = zeros(numel(names), 1);
            column(1:numel(independent)) = max(independent, 0);
            column(end) = 1 - sum(column(1:numel(independent)));
            if column(end) < -1e-12
                return
            end
            point = calphad.equilibrium.constitution_energy(database, phase, {column}, T);
            ok = point.ok;
            if ~ok
                return
            end
            value = point.G_atom - calphad.equilibrium.aligned_x(point, symbols)' * mu;
            grad = [];
            hessian = [];
        end

        function value = second_difference(database, phase, names, independent, symbols, mu, T, i, j, step, base)
            n = numel(independent);
            if i == j
                plus = zeros(n, 1);
                minus = zeros(n, 1);
                plus(i) = step;
                minus(i) = -step;
                value = (calphad.equilibrium.shift_value(database, phase, names, independent, symbols, mu, T, plus) ...
                    - 2 * base ...
                    + calphad.equilibrium.shift_value(database, phase, names, independent, symbols, mu, T, minus)) / step^2;
            else
                pp = zeros(n, 1);
                pm = zeros(n, 1);
                mp = zeros(n, 1);
                mm = zeros(n, 1);
                pp(i) = step;
                pp(j) = step;
                pm(i) = step;
                pm(j) = -step;
                mp(i) = -step;
                mp(j) = step;
                mm(i) = -step;
                mm(j) = -step;
                value = (calphad.equilibrium.shift_value(database, phase, names, independent, symbols, mu, T, pp) ...
                    - calphad.equilibrium.shift_value(database, phase, names, independent, symbols, mu, T, pm) ...
                    - calphad.equilibrium.shift_value(database, phase, names, independent, symbols, mu, T, mp) ...
                    + calphad.equilibrium.shift_value(database, phase, names, independent, symbols, mu, T, mm)) / (4 * step^2);
            end
            if ~isfinite(value)
                value = double(i == j);
            end
        end

        function mu = substitutional_potentials(database, phase, y, symbols, T)
            point = calphad.equilibrium.constitution_energy(database, phase, y, T);
            mu = nan(numel(symbols), 1);
            if ~point.ok
                return
            end
            x = calphad.equilibrium.aligned_x(point, symbols);
            c = numel(symbols);
            if c == 1
                mu = point.G_atom;
                return
            end
            step = 1e-5;
            dG = zeros(c - 1, 1);
            for i = 1:c - 1
                xp = x;
                xm = x;
                xp(i) = xp(i) + step;
                xp(c) = xp(c) - step;
                xm(i) = xm(i) - step;
                xm(c) = xm(c) + step;
                Gp = calphad.equilibrium.energy_at_composition(database, phase, symbols, xp, T);
                Gm = calphad.equilibrium.energy_at_composition(database, phase, symbols, xm, T);
                if isfinite(Gp) && isfinite(Gm)
                    dG(i) = (Gp - Gm) / (2 * step);
                elseif isfinite(Gp)
                    dG(i) = (Gp - point.G_atom) / step;
                elseif isfinite(Gm)
                    dG(i) = (point.G_atom - Gm) / step;
                else
                    return
                end
            end
            mu(c) = point.G_atom - x(1:c - 1)' * dG;
            mu(1:c - 1) = mu(c) + dG;
        end

        function G = energy_at_composition(database, phase, symbols, x, T)
            G = NaN;
            if any(x < -1e-8) || abs(sum(x) - 1) > 1e-6
                return
            end
            x = max(x, 0);
            x = x / sum(x);
            y = calphad.equilibrium.project_substitutional(phase, symbols, x);
            if isempty(y)
                return
            end
            point = calphad.equilibrium.constitution_energy(database, phase, y, T);
            if point.ok
                G = point.G_atom;
            end
        end

        function value = shift_value(database, phase, names, independent, symbols, mu, T, shift)
            [value, ~, ~, ok] = calphad.equilibrium.lagrangian_scalar( ...
                database, phase, names, independent + shift, symbols, mu, T);
            if ~ok
                value = inf;
            end
        end

        function found = empty_invariants()
            found = struct('T', {}, 'kind', {}, 'name', {}, 'phases', {}, 'x', {}, 'gap', {});
        end

        function ties = empty_ties()
            ties = struct('T', {}, 'x_left', {}, 'x_right', {}, 'G_left', {}, 'G_right', {}, ...
                'phase_left', {}, 'phase_right', {});
        end

        function ties = hull_ties(database, x_symbol, T, phase_names, options)
            samples = calphad.equilibrium.collect_binary( ...
                database, phase_names, x_symbol, T, options.grid_n);
            ties = calphad.equilibrium.ties_from_samples(samples, T);
        end

        function ties = ties_from_samples(samples, T)
            ties = calphad.equilibrium.empty_ties();
            if isempty(samples)
                return
            end
            hull = calphad.equilibrium.binary_lower_hull( ...
                [samples.x], [samples.G], {samples.phase});
            for edge = 1:numel(hull.tie)
                if ~hull.tie(edge)
                    continue
                end
                ties(end + 1) = struct( ... %#ok<AGROW>
                    'T', T, ...
                    'x_left', hull.x(edge), ...
                    'x_right', hull.x(edge + 1), ...
                    'G_left', hull.G(edge), ...
                    'G_right', hull.G(edge + 1), ...
                    'phase_left', hull.label{edge}, ...
                    'phase_right', hull.label{edge + 1});
            end
        end

        function keys = tie_keys(ties)
            keys = {};
            for k = 1:numel(ties)
                keys{end + 1} = [ties(k).phase_left, '|', ties(k).phase_right]; %#ok<AGROW>
            end
            if ~isempty(keys)
                keys = unique(keys);
            end
        end

        function spec = classify_tie_change(ties_lo, ties_hi)
        %CLASSIFY_TIE_CHANGE One tie-line exchanged for the two that meet it.
            spec = [];
            only_lo = setdiff(calphad.equilibrium.tie_keys(ties_lo), calphad.equilibrium.tie_keys(ties_hi));
            only_hi = setdiff(calphad.equilibrium.tie_keys(ties_hi), calphad.equilibrium.tie_keys(ties_lo));
            if numel(only_hi) == 2 && numel(only_lo) == 1
                joined = calphad.equilibrium.join_ties(only_hi);
                if isempty(joined) || ~strcmp(joined.outer, only_lo{1})
                    return
                end
                spec = joined;
                spec.mid_stable_above = true;
            elseif numel(only_lo) == 2 && numel(only_hi) == 1
                joined = calphad.equilibrium.join_ties(only_lo);
                if isempty(joined) || ~strcmp(joined.outer, only_hi{1})
                    return
                end
                spec = joined;
                spec.mid_stable_above = false;
            end
        end

        function joined = join_ties(keys)
            joined = [];
            if numel(keys) ~= 2
                return
            end
            ends = cell(2, 2);
            for k = 1:2
                parts = strsplit(keys{k}, '|');
                if numel(parts) ~= 2
                    return
                end
                ends{k, 1} = parts{1};
                ends{k, 2} = parts{2};
            end
            if strcmp(ends{1, 2}, ends{2, 1})
                left = ends{1, 1};
                mid = ends{1, 2};
                right = ends{2, 2};
            elseif strcmp(ends{2, 2}, ends{1, 1})
                left = ends{2, 1};
                mid = ends{2, 2};
                right = ends{1, 2};
            else
                return
            end
            joined.left = left;
            joined.mid = mid;
            joined.right = right;
            joined.outer = [left, '|', right];
        end

        function kind = invariant_kind(spec)
            kind = '';
            mid_liquid = strcmp(spec.mid, 'LIQUID');
            outer_liquid = strcmp(spec.left, 'LIQUID') || strcmp(spec.right, 'LIQUID');
            if spec.mid_stable_above && mid_liquid && ~outer_liquid
                kind = 'eutectic';
            elseif spec.mid_stable_above && ~mid_liquid
                kind = 'eutectoid';
            elseif ~spec.mid_stable_above && ~mid_liquid && outer_liquid
                kind = 'peritectic';
            elseif ~spec.mid_stable_above && ~mid_liquid && ~outer_liquid
                kind = 'peritectoid';
            end
        end

        function items = search_bracket(database, x_symbol, phase_names, options, T_lo, T_hi, ties_lo, ties_hi, depth)
            items = {};
            if T_hi <= T_lo
                return
            end
            spec = calphad.equilibrium.classify_tie_change(ties_lo, ties_hi);
            if ~isempty(spec)
                item = calphad.equilibrium.finish_invariant( ...
                    database, x_symbol, phase_names, options, T_lo, T_hi, spec);
                if ~isempty(item)
                    items = {item};
                end
                return
            end
            if depth >= 6 || T_hi - T_lo <= 1
                return
            end
            if isequal(sort(calphad.equilibrium.tie_keys(ties_lo)), sort(calphad.equilibrium.tie_keys(ties_hi)))
                return
            end
            T_mid = 0.5 * (T_lo + T_hi);
            ties_mid = calphad.equilibrium.hull_ties(database, x_symbol, T_mid, phase_names, options);
            items = [ ...
                calphad.equilibrium.search_bracket(database, x_symbol, phase_names, options, T_lo, T_mid, ties_lo, ties_mid, depth + 1), ...
                calphad.equilibrium.search_bracket(database, x_symbol, phase_names, options, T_mid, T_hi, ties_mid, ties_hi, depth + 1)];
        end

        function item = finish_invariant(database, x_symbol, phase_names, options, T_lo, T_hi, spec)
            item = [];
            kind = calphad.equilibrium.invariant_kind(spec);
            if isempty(kind)
                return
            end
            [gap_lo, ~] = calphad.equilibrium.tangent_gap( ...
                database, x_symbol, T_lo, phase_names, options, spec.left, spec.mid, spec.right);
            [gap_hi, ~] = calphad.equilibrium.tangent_gap( ...
                database, x_symbol, T_hi, phase_names, options, spec.left, spec.mid, spec.right);
            if ~isfinite(gap_lo) || ~isfinite(gap_hi)
                return
            end
            if abs(gap_lo) <= 1e-4
                T_star = T_lo;
            elseif abs(gap_hi) <= 1e-4
                T_star = T_hi;
            elseif gap_lo * gap_hi > 0
                return
            else
                while T_hi - T_lo > 0.25
                    T_mid = 0.5 * (T_lo + T_hi);
                    [gap_mid, ~] = calphad.equilibrium.tangent_gap( ...
                        database, x_symbol, T_mid, phase_names, options, spec.left, spec.mid, spec.right);
                    if ~isfinite(gap_mid)
                        break
                    end
                    if abs(gap_mid) <= 1e-4 || gap_mid * gap_lo <= 0
                        T_hi = T_mid;
                        gap_hi = gap_mid;
                    else
                        T_lo = T_mid;
                        gap_lo = gap_mid;
                    end
                end
                T_star = 0.5 * (T_lo + T_hi);
            end
            [xs, gap] = calphad.equilibrium.invariant_point( ...
                database, x_symbol, T_star, phase_names, options, spec.left, spec.mid, spec.right);
            if any(~isfinite(xs)) || ~(xs(1) < xs(2) && xs(2) < xs(3)) || ~isfinite(gap) || abs(gap) > 2000
                return
            end
            item.T = T_star;
            item.kind = kind;
            item.phases = {spec.left, spec.mid, spec.right};
            item.name = sprintf('%s %s + %s + %s', kind, spec.left, spec.mid, spec.right);
            item.x = xs;
            item.gap = gap;
        end

        function [gap, xs] = tangent_gap(database, x_symbol, T, phase_names, options, left, mid, right)
            samples = calphad.equilibrium.collect_binary( ...
                database, phase_names, x_symbol, T, options.grid_n);
            ties = calphad.equilibrium.ties_from_samples(samples, T);
            [x1, G1, x3, G3, have] = calphad.equilibrium.outer_chord(ties, left, mid, right);
            xs = [NaN, NaN, NaN];
            gap = NaN;
            if ~have
                return
            end
            [gap, x2] = calphad.equilibrium.deepest_mid(samples, mid, x1, G1, x3, G3);
            if isfinite(gap) && isfinite(x2)
                xs = [x1, x2, x3];
            end
        end

        function [x1, G1, x3, G3, have] = outer_chord(ties, left, mid, right)
            x1 = NaN;
            G1 = NaN;
            x3 = NaN;
            G3 = NaN;
            have = false;
            left_mid = calphad.equilibrium.find_tie(ties, left, mid);
            mid_right = calphad.equilibrium.find_tie(ties, mid, right);
            if ~isempty(left_mid) && ~isempty(mid_right)
                x1 = left_mid.x_left;
                G1 = left_mid.G_left;
                x3 = mid_right.x_right;
                G3 = mid_right.G_right;
                have = x3 > x1;
                return
            end
            outer = calphad.equilibrium.find_tie(ties, left, right);
            if ~isempty(outer)
                x1 = outer.x_left;
                G1 = outer.G_left;
                x3 = outer.x_right;
                G3 = outer.G_right;
                have = x3 > x1;
            end
        end

        function tie = find_tie(ties, left, right)
            tie = [];
            for k = 1:numel(ties)
                if strcmp(ties(k).phase_left, left) && strcmp(ties(k).phase_right, right)
                    tie = ties(k);
                    return
                end
            end
        end

        function [gap, x_mid] = deepest_mid(samples, mid, x1, G1, x3, G3)
            gap = NaN;
            x_mid = NaN;
            span = x3 - x1;
            if ~(span > 0)
                return
            end
            slope = (G3 - G1) / span;
            best = inf;
            for k = 1:numel(samples)
                if ~strcmp(samples(k).phase, mid)
                    continue
                end
                if samples(k).x <= x1 + 1e-10 || samples(k).x >= x3 - 1e-10
                    continue
                end
                residual = samples(k).G - (G1 + slope * (samples(k).x - x1));
                if residual < best
                    best = residual;
                    x_mid = samples(k).x;
                end
            end
            if isfinite(best)
                gap = best;
            end
        end

        function [xs, gap] = invariant_point(database, x_symbol, T, phase_names, options, left, mid, right)
            samples = calphad.equilibrium.collect_binary( ...
                database, phase_names, x_symbol, T, options.grid_n);
            ties = calphad.equilibrium.ties_from_samples(samples, T);
            [x1, G1, x3, G3, have] = calphad.equilibrium.outer_chord(ties, left, mid, right);
            xs = [NaN, NaN, NaN];
            gap = NaN;
            if ~have
                return
            end
            [~, x2] = calphad.equilibrium.deepest_mid(samples, mid, x1, G1, x3, G3);
            if ~isfinite(x2)
                return
            end
            symbols = {database.elements.symbol};
            left_mid = calphad.equilibrium.find_tie(ties, left, mid);
            mid_right = calphad.equilibrium.find_tie(ties, mid, right);
            outer = calphad.equilibrium.find_tie(ties, left, right);
            if ~isempty(outer)
                [x1, G1, x3, G3] = calphad.equilibrium.refine_outer( ...
                    database, samples, symbols, x_symbol, T, options, left, right, x1, x3);
            elseif ~isempty(left_mid) && ~isempty(mid_right)
                [x1, G1, ~, ~] = calphad.equilibrium.refine_outer( ...
                    database, samples, symbols, x_symbol, T, options, left, mid, x1, left_mid.x_right);
                [~, ~, x3, G3] = calphad.equilibrium.refine_outer( ...
                    database, samples, symbols, x_symbol, T, options, mid, right, mid_right.x_left, x3);
            end
            if ~(x3 > x1) || ~isfinite(G1) || ~isfinite(G3)
                return
            end
            slope = (G3 - G1) / (x3 - x1);
            x2 = calphad.equilibrium.match_slope( ...
                database, mid, symbols, x_symbol, x2, x1, x3, slope, T);
            G2 = calphad.equilibrium.phase_energy_at(database, mid, symbols, x_symbol, x2, T);
            if ~isfinite(G2)
                return
            end
            xs = [x1, x2, x3];
            gap = G2 - (G1 + slope * (x2 - x1));
        end

        function [x_left, G_left, x_right, G_right] = refine_outer( ...
                database, samples, symbols, x_symbol, T, options, left, right, x_left, x_right)
            G_left = NaN;
            G_right = NaN;
            left_y = calphad.equilibrium.nearest_y(samples, left, x_left);
            right_y = calphad.equilibrium.nearest_y(samples, right, x_right);
            if isempty(left_y) || isempty(right_y)
                return
            end
            [x_left, left_y, x_right, right_y] = calphad.equilibrium.refine_tie( ...
                database, left, left_y, right, right_y, symbols, x_symbol, T, options);
            left_point = calphad.equilibrium.constitution_energy(database, left, left_y, T);
            right_point = calphad.equilibrium.constitution_energy(database, right, right_y, T);
            if left_point.ok
                G_left = left_point.G_atom;
            end
            if right_point.ok
                G_right = right_point.G_atom;
            end
        end

        function x_mid = match_slope(database, phase_name, symbols, x_symbol, x_mid, x_lo, x_hi, slope_target, T)
            phase = calphad.data_model.find_phase(database, phase_name);
            if ~calphad.equilibrium.binary_movable(phase) || ~(x_hi > x_lo)
                return
            end
            for iter = 1:12 %#ok<NASGU>
                [slope, ~] = calphad.equilibrium.slope_at( ...
                    database, phase, symbols, x_symbol, x_mid, T);
                if ~isfinite(slope)
                    return
                end
                residual = slope - slope_target;
                if abs(residual) < 1e-2
                    return
                end
                step = 1e-4;
                x_plus = min(x_hi - 1e-8, x_mid + step);
                if x_plus <= x_mid
                    return
                end
                [slope_plus, ~] = calphad.equilibrium.slope_at( ...
                    database, phase, symbols, x_symbol, x_plus, T);
                if ~isfinite(slope_plus)
                    return
                end
                derivative = (slope_plus - slope) / (x_plus - x_mid);
                if ~isfinite(derivative) || abs(derivative) < 1e-6
                    return
                end
                x_mid = min(x_hi - 1e-8, max(x_lo + 1e-8, x_mid - residual / derivative));
            end
        end

        function G = phase_energy_at(database, phase_name, symbols, x_symbol, x, T)
            G = NaN;
            phase = calphad.data_model.find_phase(database, phase_name);
            y = calphad.equilibrium.x_value_to_y(phase, symbols, x_symbol, x);
            if isempty(y)
                return
            end
            point = calphad.equilibrium.constitution_energy(database, phase, y, T);
            if point.ok
                slot = find(strcmp(point.elements, x_symbol), 1);
                if ~isempty(slot) && abs(point.x(slot) - x) <= 1e-4
                    G = point.G_atom;
                elseif ~calphad.equilibrium.binary_movable(phase)
                    G = point.G_atom;
                end
            end
        end

        function found = pack_invariants(items)
            found = calphad.equilibrium.empty_invariants();
            if isempty(items)
                return
            end
            kept = {};
            for k = 1:numel(items)
                item = items{k};
                duplicate = false;
                for j = 1:numel(kept)
                    if strcmp(kept{j}.kind, item.kind) && abs(kept{j}.T - item.T) < 2 ...
                            && isequal(kept{j}.phases, item.phases)
                        duplicate = true;
                        if abs(item.gap) < abs(kept{j}.gap)
                            kept{j} = item;
                        end
                        break
                    end
                end
                if ~duplicate
                    kept{end + 1} = item; %#ok<AGROW>
                end
            end
            if isempty(kept)
                return
            end
            temperatures = zeros(1, numel(kept));
            for k = 1:numel(kept)
                temperatures(k) = kept{k}.T;
            end
            [~, order] = sort(temperatures);
            kept = kept(order);
            found = [kept{:}];
        end
    end
end
