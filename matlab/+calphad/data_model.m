classdef data_model
%DATA_MODEL Records for an isobaric CALPHAD calculation.
%   Energies are in J/mol, temperature is in K, and pressure is in Pa.
%   The gas constant is R = 8.314462618 J/(mol*K). The Gibbs models are
%   for a fixed pressure of 1 bar = 101325 Pa. The SER reference state is
%   the enthalpy of the stable element at T_SER = 298.15 K and 1 bar.
%
%   A named map (element amounts, stoichiometry, chemical potentials,
%   activities, atom fractions) is a struct with fields symbols (cell row
%   of names) and values (double row). Constructors also accept a scalar
%   struct whose fields are the names, such as struct('CU', 1, 'SN', 2),
%   and an empty struct for the vacancy species.
%
%   A constituent array is one cell per sublattice. A flat list such as
%   {'CU','SN'} is one sublattice. A nested list such as {{'AL'},{'O'}}
%   is one constituent on each of two sublattices.

    properties (Constant)
        R = 8.314462618      % J/(mol*K)
        P_BAR = 101325       % Pa, 1 bar
        T_SER = 298.15       % K, SER temperature
    end

    methods (Static)
        function element = element_record(symbol, atomic_mass, H298, S298, stable_phase)
        %ELEMENT_RECORD Element: symbol, atomic_mass, H298, S298, stable_phase.
            element.symbol = calphad.data_model.normalize_name(symbol);
            element.atomic_mass = calphad.data_model.require_real_scalar( ...
                atomic_mass, 'positive', 'atomic_mass');
            element.H298 = calphad.data_model.require_real_scalar(H298, 'any', 'H298');
            element.S298 = calphad.data_model.require_real_scalar(S298, 'any', 'S298');
            element.stable_phase = calphad.data_model.normalize_name(stable_phase);
        end

        function species = species_record(name, element_counts)
        %SPECIES_RECORD Species name and elemental stoichiometry.
        %   VA is a species with an empty element_counts map.
            if nargin < 2
                element_counts = [];
            end
            species.name = calphad.data_model.normalize_name(name);
            species.element_counts = calphad.data_model.value_map(element_counts, 'positive');
        end

        function phase = phase_record(name, site_ratios, constituents)
        %PHASE_RECORD Phase name, site ratios, and constituents on each sublattice.
            phase.name = calphad.data_model.normalize_name(name);
            phase.site_ratios = calphad.data_model.site_ratio_row(site_ratios);
            phase.constituents = calphad.data_model.constituent_array(constituents);
            if numel(phase.site_ratios) ~= numel(phase.constituents)
                error('calphad:InvalidRecord', ...
                    'Phase %s has %d site ratios and %d sublattices.', ...
                    phase.name, numel(phase.site_ratios), numel(phase.constituents));
            end
        end

        function fun = function_record(name, pieces, depends_on)
        %FUNCTION_RECORD Named piecewise Gibbs function.
        %   depends_on lists function names used by the pieces. The
        %   expression tree is what evaluation follows.
            if nargin < 3
                depends_on = {};
            end
            fun.name = calphad.data_model.normalize_name(name);
            fun.pieces = calphad.data_model.normalize_pieces(pieces);
            fun.depends_on = calphad.data_model.name_list(depends_on);
        end

        function parameter = parameter_record(kind, phase_name, constituents, degree, pieces, ref)
        %PARAMETER_RECORD A G, L, TC, or BMAGN parameter and its temperature pieces.
        %   kind is 'G', 'L', 'TC', or 'BMAGN'. A G parameter has degree 0
        %   and one constituent on each sublattice. L, TC, and BMAGN share
        %   the composition polynomial. Two constituents on one sublattice
        %   are one Redlich-Kister power, and degree is that power. Three
        %   constituents on one sublattice are one ternary interaction:
        %   degree 0, 1, or 2 selects which constituent's Muggianu fraction
        %   multiplies it. A lone degree 0 is the symmetric product of the
        %   three site fractions. One constituent on every sublattice and
        %   degree 0 is an end-member. ref is a source tag.
            if nargin < 6
                ref = '';
            end
            kind = calphad.data_model.normalize_name(kind);
            if ~strcmp(kind, 'G') && ~strcmp(kind, 'L') && ~strcmp(kind, 'TC') && ~strcmp(kind, 'BMAGN')
                error('calphad:InvalidRecord', 'Parameter kind must be G, L, TC, or BMAGN.');
            end
            constituents = calphad.data_model.constituent_array(constituents);
            if strcmp(kind, 'G')
                if nargin < 4 || isempty(degree)
                    degree = 0;
                end
                degree = double(degree);
                if ~isscalar(degree) || ~isreal(degree) || degree ~= 0
                    error('calphad:InvalidRecord', 'A G parameter has degree 0.');
                end
                for s = 1:numel(constituents)
                    if numel(constituents{s}) ~= 1
                        error('calphad:InvalidRecord', ...
                            'A G parameter lists one constituent on each sublattice.');
                    end
                end
            else
                degree = calphad.data_model.require_real_scalar(degree, 'nonnegative', 'degree');
                if degree ~= floor(degree)
                    error('calphad:InvalidRecord', ...
                        'Redlich-Kister degree must be a nonnegative integer.');
                end
            end
            parameter.kind = kind;
            parameter.phase = calphad.data_model.normalize_name(phase_name);
            parameter.constituent_array = constituents;
            parameter.degree = double(degree);
            parameter.pieces = calphad.data_model.normalize_pieces(pieces);
            parameter.ref = calphad.data_model.normalize_ref(ref);
        end

        function p = piece(T_low, T_high, coeff_or_expr)
        %PIECE One temperature interval and either eight SGTE coefficients or an expression.
        %   Coefficients are (a, b, c, d, e, f, g, h) for
        %   a + b*T + c*T*ln(T) + d*T^2 + e*T^3 + f/T + g*T^7 + h*T^(-9).
            if isnumeric(coeff_or_expr)
                coeff = calphad.data_model.coeff_row(coeff_or_expr);
                expr = [];
            elseif isstruct(coeff_or_expr)
                coeff = [];
                expr = calphad.data_model.normalize_expr(coeff_or_expr);
            else
                error('calphad:InvalidRecord', ...
                    'A piece holds eight coefficients or an expression.');
            end
            p = struct('T_low', double(T_low), 'T_high', double(T_high), ...
                'coeff', coeff, 'expr', expr);
            p = calphad.data_model.normalize_piece(p);
        end

        function lists = constituent_array(raw)
        %CONSTITUENT_ARRAY Normalize a sublattice constituent array.
            lists = calphad.data_model.parse_constituent_array(raw);
            for s = 1:numel(lists)
                if isempty(lists{s})
                    error('calphad:InvalidRecord', ...
                        'A sublattice needs at least one constituent.');
                end
                if numel(unique(lists{s})) ~= numel(lists{s})
                    error('calphad:InvalidRecord', ...
                        'Duplicate constituent on a sublattice.');
                end
            end
        end

        function expr = expr_number(value)
        %EXPR_NUMBER Numeric leaf of a Gibbs expression.
            value = calphad.data_model.require_real_scalar(value, 'any', 'number');
            expr = struct('type', 'number', 'value', value);
        end

        function expr = expr_T()
        %EXPR_T Temperature leaf, in K.
            expr = struct('type', 'T');
        end

        function expr = expr_ln_T()
        %EXPR_LN_T Natural log of temperature. LN(T) in the plan grammar.
            expr = struct('type', 'lnT');
        end

        function expr = expr_function(name)
        %EXPR_FUNCTION Reference to a named piecewise function.
            expr = struct('type', 'function', 'name', calphad.data_model.normalize_name(name));
        end

        function expr = expr_neg(arg)
        %EXPR_NEG Unary minus.
            expr = struct('type', 'neg', 'arg', calphad.data_model.normalize_expr(arg));
        end

        function expr = expr_add(left, right)
        %EXPR_ADD Sum of two expressions.
            expr = calphad.data_model.expr_binary('add', left, right);
        end

        function expr = expr_sub(left, right)
        %EXPR_SUB Difference of two expressions.
            expr = calphad.data_model.expr_binary('sub', left, right);
        end

        function expr = expr_mul(left, right)
        %EXPR_MUL Product of two expressions.
            expr = calphad.data_model.expr_binary('mul', left, right);
        end

        function expr = expr_div(left, right)
        %EXPR_DIV Quotient of two expressions.
            expr = calphad.data_model.expr_binary('div', left, right);
        end

        function db = database(elements, species, functions, phases, parameters)
        %DATABASE Elements, species, functions, phases, and parameters.
            if nargin < 5
                parameters = [];
            end
            db.elements = calphad.data_model.record_row(elements);
            db.species = calphad.data_model.record_row(species);
            db.functions = calphad.data_model.record_row(functions);
            db.phases = calphad.data_model.record_row(phases);
            db.parameters = calphad.data_model.record_row(parameters);
            calphad.data_model.assert_unique_names(db.elements, 'symbol', 'element');
            calphad.data_model.assert_unique_names(db.species, 'name', 'species');
            calphad.data_model.assert_unique_names(db.functions, 'name', 'function');
            calphad.data_model.assert_unique_names(db.phases, 'name', 'phase');
            calphad.data_model.assert_database_links(db);
        end

        function c = conditions(T, N, P)
        %CONDITIONS Temperature, pressure, and elemental amounts.
        %   P defaults to 1 bar = 101325 Pa. N is absolute amounts, not
        %   mole fractions. Use conditions_from_mole_fractions to scale a
        %   composition so the amounts sum to 1.
            if nargin < 2
                error('calphad:InvalidRecord', ...
                    'conditions needs temperature and element amounts.');
            end
            if nargin < 3
                P = [];
            end
            if isempty(P)
                P = calphad.data_model.P_BAR;
            end
            c.T = calphad.data_model.require_real_scalar(T, 'positive', 'T');
            c.P = calphad.data_model.require_real_scalar(P, 'positive', 'P');
            c.N = calphad.data_model.value_map(N, 'nonnegative');
            if isempty(c.N.symbols)
                error('calphad:InvalidRecord', ...
                    'conditions needs at least one element amount.');
            end
        end

        function c = conditions_from_mole_fractions(T, symbols, mole_fractions, P)
        %CONDITIONS_FROM_MOLE_FRACTIONS Convert a composition to amounts that sum to 1.
            if nargin < 4
                P = [];
            end
            symbols = calphad.data_model.name_list(symbols);
            x = double(mole_fractions(:).');
            if numel(x) ~= numel(symbols) || ~isreal(x) || any(~isfinite(x)) || any(x < 0)
                error('calphad:InvalidRecord', ...
                    'Mole fractions must be nonnegative, finite, and aligned with the symbols.');
            end
            total = sum(x);
            if total <= 0
                error('calphad:InvalidRecord', ...
                    'Mole fractions must sum to a positive amount.');
            end
            amounts.symbols = symbols;
            amounts.values = x / total;
            c = calphad.data_model.conditions(T, amounts, P);
        end

        function entry = constitution_entry(phase_name, y, amount)
        %CONSTITUTION_ENTRY Site fractions and formula-unit amount of one phase.
        %   y is one vector, or one cell per sublattice. amount is in
        %   formula units.
            entry.name = calphad.data_model.normalize_name(phase_name);
            entry.y = calphad.data_model.site_fraction_lists(y);
            entry.amount = calphad.data_model.require_real_scalar(amount, 'any', 'amount');
        end

        function c = constitution(entries)
        %CONSTITUTION Phase constitutions. phases is a cell of entries.
            c.phases = calphad.data_model.as_cell(entries);
            for k = 1:numel(c.phases)
                entry = c.phases{k};
                c.phases{k} = calphad.data_model.constitution_entry( ...
                    entry.name, entry.y, entry.amount);
            end
        end

        function phase = equilibrium_phase(name, amount, site_fractions, atom_fractions, G_m)
        %EQUILIBRIUM_PHASE One stable phase in an equilibrium result.
            phase.name = calphad.data_model.normalize_name(name);
            phase.amount = calphad.data_model.require_real_scalar(amount, 'any', 'amount');
            phase.site_fractions = calphad.data_model.site_fraction_lists(site_fractions);
            phase.atom_fractions = calphad.data_model.value_map(atom_fractions, 'nonnegative');
            phase.G_m = calphad.data_model.require_real_scalar(G_m, 'any', 'G_m');
        end

        function result = equilibrium_result(T, P, converged, phases, chemical_potentials, ...
                activities_ser, activities_raoult, total_G, mass_residual)
        %EQUILIBRIUM_RESULT Schema for a fixed-T, fixed-P equilibrium.
        %   With no arguments, returns an empty result. Otherwise every
        %   field is required. This record does not solve the equilibrium.
            if nargin == 0
                result.T = NaN;
                result.P = NaN;
                result.converged = false;
                result.phases = {};
                result.chemical_potentials = calphad.data_model.empty_map();
                result.activities_ser = calphad.data_model.empty_map();
                result.activities_raoult = calphad.data_model.empty_map();
                result.total_G = NaN;
                result.mass_residual = NaN;
                return
            end
            if nargin ~= 9
                error('calphad:InvalidRecord', ...
                    'equilibrium_result takes no arguments or all nine fields.');
            end
            result.T = calphad.data_model.require_real_scalar(T, 'positive', 'T');
            result.P = calphad.data_model.require_real_scalar(P, 'positive', 'P');
            result.converged = calphad.data_model.require_logical(converged);
            result.phases = calphad.data_model.as_cell(phases);
            for k = 1:numel(result.phases)
                phase = result.phases{k};
                result.phases{k} = calphad.data_model.equilibrium_phase( ...
                    phase.name, phase.amount, phase.site_fractions, ...
                    phase.atom_fractions, phase.G_m);
            end
            result.chemical_potentials = calphad.data_model.value_map(chemical_potentials, 'any');
            result.activities_ser = calphad.data_model.value_map(activities_ser, 'nonnegative');
            result.activities_raoult = calphad.data_model.value_map(activities_raoult, 'nonnegative');
            result.total_G = calphad.data_model.require_real_scalar(total_G, 'any', 'total_G');
            result.mass_residual = calphad.data_model.require_real_scalar( ...
                mass_residual, 'any', 'mass_residual');
        end

        function d = diagram()
        %DIAGRAM Empty phase-diagram record: boundaries, tie-lines, invariants, labels.
            segment = struct('T', {}, 'x_left', {}, 'x_right', {}, ...
                'phase_left', {}, 'phase_right', {});
            d.boundaries = segment;
            d.tie_lines = segment;
            d.invariants = struct('T', {}, 'phases', {}, 'x', {});
            d.region_labels = struct('label', {}, 'phases', {});
        end

        function options = solver_options(varargin)
        %SOLVER_OPTIONS Defaults used by the later equilibrium solver.
        %   grid_n = 201 samples on a binary composition axis,
        %   tol_mass = 1e-8 relative to total moles, tol_mu = 1e-3 J/mol,
        %   tol_y = 1e-10, max_iter = 50. A compound-energy grid uses 21
        %   samples along each independent site fraction; that choice is
        %   made by the later solver, which can pass grid_n = 21.
            if mod(numel(varargin), 2) ~= 0
                error('calphad:InvalidRecord', ...
                    'solver_options name-value arguments must come in pairs.');
            end
            options.grid_n = 201;
            options.tol_mass = 1e-8;
            options.tol_mu = 1e-3;
            options.tol_y = 1e-10;
            options.max_iter = 50;
            for k = 1:2:numel(varargin)
                key = varargin{k};
                if isstring(key) && isscalar(key)
                    key = char(key);
                end
                if ~ischar(key) || ~isfield(options, key)
                    error('calphad:InvalidRecord', 'Unknown solver option.');
                end
                options.(key) = varargin{k + 1};
            end
            options.grid_n = calphad.data_model.require_real_scalar( ...
                options.grid_n, 'positive', 'grid_n');
            options.tol_mass = calphad.data_model.require_real_scalar( ...
                options.tol_mass, 'positive', 'tol_mass');
            options.tol_mu = calphad.data_model.require_real_scalar( ...
                options.tol_mu, 'positive', 'tol_mu');
            options.tol_y = calphad.data_model.require_real_scalar( ...
                options.tol_y, 'positive', 'tol_y');
            options.max_iter = calphad.data_model.require_real_scalar( ...
                options.max_iter, 'positive', 'max_iter');
            if options.grid_n ~= floor(options.grid_n) || options.max_iter ~= floor(options.max_iter)
                error('calphad:InvalidRecord', 'grid_n and max_iter must be positive integers.');
            end
        end

        function value = map_value(map, symbol, default_value)
        %MAP_VALUE Look up one entry in a symbols/values map.
            symbol = calphad.data_model.normalize_name(symbol);
            for k = 1:numel(map.symbols)
                if strcmp(map.symbols{k}, symbol)
                    value = map.values(k);
                    return
                end
            end
            if nargin >= 3
                value = default_value;
                return
            end
            error('calphad:NotFound', 'Map has no entry for %s.', symbol);
        end

        function element = find_element(database, symbol)
        %FIND_ELEMENT Element record with this symbol.
            element = calphad.data_model.find_named(database.elements, 'symbol', symbol, 'Element');
        end

        function species = find_species(database, name)
        %FIND_SPECIES Species record with this name.
            species = calphad.data_model.find_named(database.species, 'name', name, 'Species');
        end

        function phase = find_phase(database, name)
        %FIND_PHASE Phase record with this name.
            phase = calphad.data_model.find_named(database.phases, 'name', name, 'Phase');
        end

        function fun = find_function(database, name)
        %FIND_FUNCTION Piecewise function with this name.
            fun = calphad.data_model.find_named(database.functions, 'name', name, 'Function');
        end

        function parameter = find_parameter(database, kind, phase_name, constituents, degree)
        %FIND_PARAMETER The G or L parameter for a phase and constituent array.
        %   degree is optional. Pass 0 for an end-member G parameter.
            kind = calphad.data_model.normalize_name(kind);
            phase_name = calphad.data_model.normalize_name(phase_name);
            constituents = calphad.data_model.constituent_array(constituents);
            if nargin < 5
                degree = [];
            end
            matches = [];
            for k = 1:numel(database.parameters)
                parameter = database.parameters(k);
                if ~strcmp(parameter.kind, kind) || ~strcmp(parameter.phase, phase_name)
                    continue
                end
                if ~calphad.data_model.constituents_equal(parameter.constituent_array, constituents)
                    continue
                end
                if ~isempty(degree) && parameter.degree ~= degree
                    continue
                end
                matches(end + 1) = k; %#ok<AGROW>
            end
            label = calphad.data_model.format_constituents(constituents);
            if isempty(matches)
                error('calphad:NotFound', ...
                    'No %s parameter for phase %s constituents %s.', kind, phase_name, label);
            end
            if numel(matches) > 1
                error('calphad:Ambiguous', ...
                    'More than one %s parameter for phase %s constituents %s.', ...
                    kind, phase_name, label);
            end
            parameter = database.parameters(matches);
        end
    end

    methods (Static, Access = private)
        function name = normalize_name(value)
            if isstring(value)
                if ~isscalar(value)
                    error('calphad:InvalidRecord', 'A name must be one text value.');
                end
                value = char(value);
            end
            if ~ischar(value) || isempty(strtrim(value))
                error('calphad:InvalidRecord', 'A name must be nonempty text.');
            end
            name = upper(strtrim(value));
            if size(name, 1) ~= 1 || ~isvarname(name)
                error('calphad:InvalidRecord', ...
                    'Name "%s" must be a letter followed by letters, digits, or underscore.', name);
            end
        end

        function names = name_list(names)
            if isempty(names)
                names = {};
                return
            end
            if isstring(names)
                names = cellstr(names(:).');
            elseif ischar(names)
                names = {names};
            elseif iscell(names)
                names = names(:).';
            else
                error('calphad:InvalidRecord', 'Expected a list of names.');
            end
            for k = 1:numel(names)
                names{k} = calphad.data_model.normalize_name(names{k});
            end
            if numel(unique(names)) ~= numel(names)
                error('calphad:InvalidRecord', 'Duplicate name in a list.');
            end
        end

        function value = require_real_scalar(value, mode, label)
            if ~isscalar(value) || ~isnumeric(value) || ~isreal(value) || ~isfinite(value)
                error('calphad:InvalidRecord', '%s must be a finite real scalar.', label);
            end
            value = double(value);
            if strcmp(mode, 'positive') && value <= 0
                error('calphad:InvalidRecord', '%s must be positive.', label);
            elseif strcmp(mode, 'nonnegative') && value < 0
                error('calphad:InvalidRecord', '%s must be nonnegative.', label);
            elseif ~strcmp(mode, 'positive') && ~strcmp(mode, 'nonnegative') && ~strcmp(mode, 'any')
                error('calphad:InvalidRecord', 'Unknown numeric mode.');
            end
        end

        function value = require_logical(value)
            if islogical(value) && isscalar(value)
                return
            end
            if isnumeric(value) && isscalar(value) && isreal(value) && (value == 0 || value == 1)
                value = logical(value);
                return
            end
            error('calphad:InvalidRecord', 'converged must be true or false.');
        end

        function ref = normalize_ref(ref)
            if isstring(ref)
                if ~isscalar(ref)
                    error('calphad:InvalidRecord', 'Parameter ref must be text.');
                end
                ref = char(ref);
            end
            if ~ischar(ref) || size(ref, 1) > 1
                error('calphad:InvalidRecord', 'Parameter ref must be text.');
            end
            ref = strtrim(ref);
        end

        function coeff = coeff_row(coeff)
            if ~isnumeric(coeff) || ~isreal(coeff) || numel(coeff) ~= 8 || any(~isfinite(coeff(:)))
                error('calphad:InvalidRecord', ...
                    'SGTE coefficients must be eight finite numbers (a, b, c, d, e, f, g, h).');
            end
            coeff = double(coeff(:).');
        end

        function ratios = site_ratio_row(ratios)
            if ~isnumeric(ratios) || ~isreal(ratios) || isempty(ratios) || ~isvector(ratios)
                error('calphad:InvalidRecord', 'Site ratios must be a nonempty real vector.');
            end
            ratios = double(ratios(:).');
            if any(~isfinite(ratios)) || any(ratios <= 0)
                error('calphad:InvalidRecord', 'Site ratios must be positive and finite.');
            end
        end

        function lists = parse_constituent_array(raw)
            if ischar(raw) || (isstring(raw) && isscalar(raw))
                lists = {{calphad.data_model.normalize_name(raw)}};
                return
            end
            if ~iscell(raw) || isempty(raw)
                error('calphad:InvalidRecord', 'A constituent array must be nonempty.');
            end
            nested = false;
            for k = 1:numel(raw)
                if iscell(raw{k})
                    nested = true;
                end
            end
            if ~nested
                names = cell(1, numel(raw));
                for k = 1:numel(raw)
                    names{k} = calphad.data_model.normalize_name(raw{k});
                end
                lists = {names};
                return
            end
            lists = cell(1, numel(raw));
            for k = 1:numel(raw)
                entry = raw{k};
                if ischar(entry) || (isstring(entry) && isscalar(entry))
                    lists{k} = {calphad.data_model.normalize_name(entry)};
                elseif iscell(entry) && ~isempty(entry)
                    names = cell(1, numel(entry));
                    for j = 1:numel(entry)
                        names{j} = calphad.data_model.normalize_name(entry{j});
                    end
                    lists{k} = names;
                else
                    error('calphad:InvalidRecord', ...
                        'Each sublattice lists one or more constituent names.');
                end
            end
        end

        function y = site_fraction_lists(y)
            if isnumeric(y)
                y = {calphad.data_model.column_vector(y)};
                return
            end
            if ~iscell(y) || isempty(y)
                error('calphad:InvalidRecord', ...
                    'Site fractions are a numeric vector or one vector per sublattice.');
            end
            for k = 1:numel(y)
                y{k} = calphad.data_model.column_vector(y{k});
            end
            y = y(:).';
        end

        function v = column_vector(v)
            if ~isnumeric(v) || ~isreal(v) || isempty(v) || ~isvector(v) || any(~isfinite(v(:)))
                error('calphad:InvalidRecord', 'Site fractions must be finite real numbers.');
            end
            v = double(v(:));
        end

        function map = empty_map()
            map.symbols = {};
            map.values = [];
        end

        function map = value_map(input, mode)
            if nargin < 2
                mode = 'any';
            end
            if isempty(input) || (isstruct(input) && isscalar(input) && isempty(fieldnames(input)))
                map = calphad.data_model.empty_map();
                return
            end
            if ~isstruct(input) || ~isscalar(input)
                error('calphad:InvalidRecord', ...
                    'A map must be a scalar struct.');
            end
            if isfield(input, 'symbols') && isfield(input, 'values')
                symbols = calphad.data_model.name_list(input.symbols);
                values = input.values;
                if ~isnumeric(values) || ~isreal(values)
                    error('calphad:InvalidRecord', 'Map values must be real numbers.');
                end
                values = double(values(:).');
            else
                raw_names = fieldnames(input);
                symbols = calphad.data_model.name_list(raw_names);
                values = zeros(1, numel(raw_names));
                for k = 1:numel(raw_names)
                    values(k) = input.(raw_names{k});
                end
            end
            if numel(symbols) ~= numel(values)
                error('calphad:InvalidRecord', ...
                    'A map needs the same number of symbols and values.');
            end
            for k = 1:numel(values)
                values(k) = calphad.data_model.require_real_scalar(values(k), mode, symbols{k});
            end
            map.symbols = symbols;
            map.values = values;
        end

        function p = normalize_piece(p)
            if ~isstruct(p) || ~isscalar(p)
                error('calphad:InvalidRecord', 'A piece must be a scalar struct.');
            end
            needed = {'T_low', 'T_high', 'coeff', 'expr'};
            for k = 1:numel(needed)
                if ~isfield(p, needed{k})
                    error('calphad:InvalidRecord', 'A piece is missing %s.', needed{k});
                end
            end
            T_low = p.T_low;
            T_high = p.T_high;
            if ~isscalar(T_low) || ~isscalar(T_high) || ~isnumeric(T_low) || ~isnumeric(T_high) ...
                    || ~isreal(T_low) || ~isreal(T_high) || ~isfinite(T_low) || ~isfinite(T_high) ...
                    || ~(T_low > 0) || ~(T_high > T_low)
                error('calphad:InvalidRecord', ...
                    'A piece needs 0 < T_low < T_high, both finite temperatures in K.');
            end
            has_coeff = ~isempty(p.coeff);
            has_expr = ~isempty(p.expr);
            if has_coeff == has_expr
                error('calphad:InvalidRecord', ...
                    'A piece has either eight coefficients or an expression.');
            end
            if has_coeff
                p.coeff = calphad.data_model.coeff_row(p.coeff);
                p.expr = [];
            else
                p.coeff = [];
                p.expr = calphad.data_model.normalize_expr(p.expr);
            end
            p.T_low = double(T_low);
            p.T_high = double(T_high);
        end

        function pieces = normalize_pieces(pieces)
            pieces = calphad.data_model.as_cell(pieces);
            if isempty(pieces)
                error('calphad:InvalidRecord', ...
                    'A function or parameter needs at least one temperature piece.');
            end
            for k = 1:numel(pieces)
                pieces{k} = calphad.data_model.normalize_piece(pieces{k});
            end
            lows = zeros(1, numel(pieces));
            highs = zeros(1, numel(pieces));
            for k = 1:numel(pieces)
                lows(k) = pieces{k}.T_low;
                highs(k) = pieces{k}.T_high;
            end
            [lows, order] = sort(lows);
            highs = highs(order);
            for k = 1:numel(pieces) - 1
                if highs(k) > lows(k + 1)
                    error('calphad:InvalidRecord', 'Temperature pieces overlap.');
                end
            end
        end

        function expr = normalize_expr(expr)
            if ~isstruct(expr) || ~isscalar(expr) || ~isfield(expr, 'type')
                error('calphad:BadExpression', 'An expression must be a struct with a type.');
            end
            switch expr.type
                case 'number'
                    value = calphad.data_model.require_real_scalar(expr.value, 'any', 'number');
                    expr = struct('type', 'number', 'value', value);
                case 'T'
                    expr = struct('type', 'T');
                case 'lnT'
                    expr = struct('type', 'lnT');
                case 'function'
                    expr = struct('type', 'function', 'name', ...
                        calphad.data_model.normalize_name(expr.name));
                case 'neg'
                    expr = struct('type', 'neg', 'arg', calphad.data_model.normalize_expr(expr.arg));
                case {'add', 'sub', 'mul', 'div'}
                    expr = struct('type', expr.type, ...
                        'left', calphad.data_model.normalize_expr(expr.left), ...
                        'right', calphad.data_model.normalize_expr(expr.right));
                otherwise
                    error('calphad:BadExpression', 'Unknown expression type "%s".', expr.type);
            end
        end

        function expr = expr_binary(type, left, right)
            expr = struct('type', type, ...
                'left', calphad.data_model.normalize_expr(left), ...
                'right', calphad.data_model.normalize_expr(right));
        end

        function list = as_cell(items)
            if isempty(items)
                list = {};
                return
            end
            if iscell(items)
                list = items(:).';
                return
            end
            if isstruct(items)
                list = num2cell(items(:).');
                return
            end
            error('calphad:InvalidRecord', 'Expected a record or a list of records.');
        end

        function list = record_row(items)
            if isempty(items)
                list = struct([]);
                return
            end
            cells = calphad.data_model.as_cell(items);
            for k = numel(cells):-1:1
                if ~isstruct(cells{k}) || ~isscalar(cells{k})
                    error('calphad:InvalidRecord', 'Database lists must contain records.');
                end
                list(k) = cells{k}; %#ok<AGROW>
            end
        end

        function assert_unique_names(records, field_name, label)
            if isempty(records)
                return
            end
            names = cell(1, numel(records));
            for k = 1:numel(records)
                names{k} = records(k).(field_name);
            end
            if numel(unique(names)) ~= numel(names)
                error('calphad:InvalidRecord', 'Duplicate %s name.', label);
            end
        end

        function assert_database_links(db)
            element_symbols = calphad.data_model.field_list(db.elements, 'symbol');
            species_names = calphad.data_model.field_list(db.species, 'name');
            function_names = calphad.data_model.field_list(db.functions, 'name');
            phase_names = calphad.data_model.field_list(db.phases, 'name');
            for k = 1:numel(db.elements)
                if ~any(strcmp(phase_names, db.elements(k).stable_phase))
                    error('calphad:InvalidRecord', ...
                        'Element %s stable phase %s is not in the database.', ...
                        db.elements(k).symbol, db.elements(k).stable_phase);
                end
            end
            for k = 1:numel(db.species)
                symbols = db.species(k).element_counts.symbols;
                for j = 1:numel(symbols)
                    if ~any(strcmp(element_symbols, symbols{j}))
                        error('calphad:InvalidRecord', ...
                            'Species %s lists unknown element %s.', ...
                            db.species(k).name, symbols{j});
                    end
                end
            end
            for k = 1:numel(db.phases)
                for s = 1:numel(db.phases(k).constituents)
                    names = db.phases(k).constituents{s};
                    for j = 1:numel(names)
                        if ~any(strcmp(species_names, names{j}))
                            error('calphad:InvalidRecord', ...
                                'Phase %s lists unknown species %s.', ...
                                db.phases(k).name, names{j});
                        end
                    end
                end
            end
            calphad.data_model.assert_acyclic_functions(db.functions, function_names);
            for k = 1:numel(db.parameters)
                calphad.data_model.assert_parameter_fits( ...
                    db.parameters(k), db.phases, species_names, function_names);
            end
            calphad.data_model.assert_unique_parameters(db.parameters);
        end

        function names = field_list(records, field_name)
            names = cell(1, numel(records));
            for k = 1:numel(records)
                names{k} = records(k).(field_name);
            end
        end

        function assert_parameter_fits(parameter, phases, species_names, function_names)
            phase = [];
            for k = 1:numel(phases)
                if strcmp(phases(k).name, parameter.phase)
                    phase = phases(k);
                    break
                end
            end
            if isempty(phase)
                error('calphad:InvalidRecord', ...
                    'Parameter refers to unknown phase %s.', parameter.phase);
            end
            arr = parameter.constituent_array;
            if numel(arr) ~= numel(phase.constituents)
                error('calphad:InvalidRecord', ...
                    'Parameter on %s has %d sublattices; the phase has %d.', ...
                    phase.name, numel(arr), numel(phase.constituents));
            end
            for s = 1:numel(arr)
                for j = 1:numel(arr{s})
                    name = arr{s}{j};
                    if ~any(strcmp(species_names, name))
                        error('calphad:InvalidRecord', ...
                            'Parameter on %s lists unknown species %s.', phase.name, name);
                    end
                    if ~any(strcmp(phase.constituents{s}, name))
                        error('calphad:InvalidRecord', ...
                            'Species %s is not a constituent of %s on sublattice %d.', ...
                            name, phase.name, s);
                    end
                end
            end
            for k = 1:numel(parameter.pieces)
                if ~isempty(parameter.pieces{k}.expr)
                    calphad.data_model.assert_known_functions( ...
                        calphad.data_model.expr_names(parameter.pieces{k}.expr), ...
                        function_names, parameter.phase);
                end
            end
        end

        function assert_unique_parameters(parameters)
            for i = 1:numel(parameters)
                for j = i + 1:numel(parameters)
                    a = parameters(i);
                    b = parameters(j);
                    if strcmp(a.kind, b.kind) && strcmp(a.phase, b.phase) && a.degree == b.degree ...
                            && calphad.data_model.constituents_equal(a.constituent_array, b.constituent_array)
                        error('calphad:InvalidRecord', ...
                            'Duplicate %s parameter on phase %s.', a.kind, a.phase);
                    end
                end
            end
        end

        function assert_acyclic_functions(functions, function_names)
            n = numel(functions);
            if n == 0
                return
            end
            edges = cell(1, n);
            for k = 1:n
                names = functions(k).depends_on;
                for p = 1:numel(functions(k).pieces)
                    if ~isempty(functions(k).pieces{p}.expr)
                        names = [names, calphad.data_model.expr_names(functions(k).pieces{p}.expr)]; %#ok<AGROW>
                    end
                end
                if isempty(names)
                    names = {};
                else
                    names = unique(names, 'stable');
                end
                calphad.data_model.assert_known_functions(names, function_names, functions(k).name);
                edges{k} = names;
            end
            color = zeros(1, n);
            for k = 1:n
                if color(k) == 0
                    color = calphad.data_model.visit_function(k, edges, function_names, color);
                end
            end
        end

        function color = visit_function(k, edges, function_names, color)
            color(k) = 1;
            for r = 1:numel(edges{k})
                j = find(strcmp(function_names, edges{k}{r}), 1);
                if color(j) == 1
                    error('calphad:Cycle', 'Function %s is part of a cycle.', function_names{j});
                elseif color(j) == 0
                    color = calphad.data_model.visit_function(j, edges, function_names, color);
                end
            end
            color(k) = 2;
        end

        function assert_known_functions(names, function_names, owner)
            for k = 1:numel(names)
                if ~any(strcmp(function_names, names{k}))
                    error('calphad:NotFound', ...
                        '%s refers to unknown function %s.', owner, names{k});
                end
            end
        end

        function names = expr_names(expr)
            switch expr.type
                case {'number', 'T', 'lnT'}
                    names = {};
                case 'function'
                    names = {expr.name};
                case 'neg'
                    names = calphad.data_model.expr_names(expr.arg);
                case {'add', 'sub', 'mul', 'div'}
                    names = [calphad.data_model.expr_names(expr.left), ...
                        calphad.data_model.expr_names(expr.right)];
                otherwise
                    error('calphad:BadExpression', 'Unknown expression type "%s".', expr.type);
            end
        end

        function record = find_named(records, field_name, symbol, label)
            symbol = calphad.data_model.normalize_name(symbol);
            for k = 1:numel(records)
                if strcmp(records(k).(field_name), symbol)
                    record = records(k);
                    return
                end
            end
            error('calphad:NotFound', '%s %s is not in the database.', label, symbol);
        end

        function equal = constituents_equal(a, b)
            if numel(a) ~= numel(b)
                equal = false;
                return
            end
            for s = 1:numel(a)
                if numel(a{s}) ~= numel(b{s}) || any(~strcmp(a{s}, b{s}))
                    equal = false;
                    return
                end
            end
            equal = true;
        end

        function text = format_constituents(arr)
            parts = cell(1, numel(arr));
            for k = 1:numel(arr)
                parts{k} = strjoin(arr{k}, ',');
            end
            text = strjoin(parts, ':');
        end
    end
end
