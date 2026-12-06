classdef gibbs
%GIBBS Unary SGTE Gibbs energies and their analytic temperature derivatives.
%   Pressure is fixed at 1 bar. Temperature is in K and energy is in J/mol.
%   The SER polynomial used by every coefficient piece is
%
%     G = a + b*T + c*T*ln(T) + d*T^2 + e*T^3 + f/T + g*T^7 + h*T^(-9)
%
%   with coefficients (a, b, c, d, e, f, g, h). Outside every piece the
%   functions return ok = false and NaN. They do not extrapolate.
%
%   A piece covers T_low <= T <= T_high. At a shared breakpoint the piece
%   that starts at that temperature is the one that applies, so a table of
%   contiguous pieces behaves as [T_low, T_high) plus a closed upper end
%   on the hottest piece.
%
%   Temperature derivatives follow by differentiating that polynomial.
%   dG/dT is the first derivative. d2G/dT2 is the second. Heat capacity
%   at constant pressure is Cp = -T*d2G/dT2; this module returns the
%   derivative rather than a separate Cp function. Unary and stoichiometric
%   energies here depend only on temperature, so the composition
%   derivative is 0. Ideal mixing, Redlich-Kister excess, and their
%   composition derivatives are calphad.mixing. The BCC Inden-Hillert-Jarl
%   magnetic term is calphad.magnetic.

    methods (Static)
        function [value, ok] = eval_pieces(pieces, T, database)
        %EVAL_PIECES Gibbs energy, in J/mol, of a piecewise function at T.
            if nargin < 3
                database = [];
            end
            [value, ~, ~, ok] = calphad.gibbs.evaluate(pieces, T, database, {});
        end

        function [value, ok] = eval_pieces_dT(pieces, T, database)
        %EVAL_PIECES_DT Analytic dG/dT, in J/(mol*K), of a piecewise function.
            if nargin < 3
                database = [];
            end
            [~, value, ~, ok] = calphad.gibbs.evaluate(pieces, T, database, {});
        end

        function [value, ok] = eval_pieces_dT2(pieces, T, database)
        %EVAL_PIECES_DT2 Analytic d2G/dT2, in J/(mol*K^2), of a piecewise function.
            if nargin < 3
                database = [];
            end
            [~, ~, value, ok] = calphad.gibbs.evaluate(pieces, T, database, {});
        end

        function [value, ok] = ghser(database, element, T)
        %GHSER Stable-element Gibbs energy on the SER reference, G - HSER.
        %   The function name is GHSER followed by the element symbol.
            [value, ~, ~, ok] = calphad.gibbs.ghser_derivatives(database, element, T);
        end

        function [value, ok] = ghser_dT(database, element, T)
        %GHSER_DT Analytic temperature derivative of GHSER.
            [~, value, ~, ok] = calphad.gibbs.ghser_derivatives(database, element, T);
        end

        function [value, ok] = ghser_dT2(database, element, T)
        %GHSER_DT2 Analytic second temperature derivative of GHSER.
            [~, ~, value, ok] = calphad.gibbs.ghser_derivatives(database, element, T);
        end

        function [value, ok] = lattice_stability(database, element, phase, T)
        %LATTICE_STABILITY G(phase) - G(stable) for one element, in J/mol.
        %   The stable phase returns 0 when GHSER is defined at T. Any other
        %   one-sublattice phase returns its end-member energy minus GHSER.
        %   The stored end-member already includes the GHSER reference, as a
        %   TDB G parameter does.
            [value, ~, ~, ok] = calphad.gibbs.lattice_derivatives(database, element, phase, T);
        end

        function [value, ok] = lattice_stability_dT(database, element, phase, T)
        %LATTICE_STABILITY_DT Analytic d/dT of the lattice stability.
            [~, value, ~, ok] = calphad.gibbs.lattice_derivatives(database, element, phase, T);
        end

        function [value, ok] = lattice_stability_dT2(database, element, phase, T)
        %LATTICE_STABILITY_DT2 Analytic d2/dT2 of the lattice stability.
            [~, ~, value, ok] = calphad.gibbs.lattice_derivatives(database, element, phase, T);
        end

        function [value, ok] = endmember_G(database, phase, constituents, T)
        %ENDMEMBER_G End-member Gibbs energy per formula unit, in J/mol.
        %   This is the G parameter, including SER references of its elements
        %   when that parameter's expression contains them. Stoichiometric
        %   compounds use G = sum_i nu_i*GHSER_i(T) + formation(T). The
        %   references are not added a second time.
            [value, ~, ~, ok] = calphad.gibbs.endmember_derivatives( ...
                database, phase, constituents, T);
        end

        function [value, ok] = endmember_G_dT(database, phase, constituents, T)
        %ENDMEMBER_G_DT Analytic d/dT of an end-member energy.
            [~, value, ~, ok] = calphad.gibbs.endmember_derivatives( ...
                database, phase, constituents, T);
        end

        function [value, ok] = endmember_G_dT2(database, phase, constituents, T)
        %ENDMEMBER_G_DT2 Analytic d2/dT2 of an end-member energy.
            [~, ~, value, ok] = calphad.gibbs.endmember_derivatives( ...
                database, phase, constituents, T);
        end

        function dG = composition_derivative(database, phase, constituents)
        %COMPOSITION_DERIVATIVE Composition derivative of a unary or stoichiometric energy.
        %   Those energies are functions of temperature only, so the
        %   derivative is 0. A phase with more than one constituent on a
        %   sublattice is a solution; its mixing derivatives are not
        %   implemented here.
            phase = calphad.data_model.find_phase(database, phase);
            for s = 1:numel(phase.constituents)
                if numel(phase.constituents{s}) ~= 1
                    error('calphad:NotStoichiometric', ...
                        ['Phase %s has more than one constituent on a sublattice. ', ...
                         'Mixing derivatives are not implemented. Unary and ', ...
                         'stoichiometric energies in this module depend only on temperature.'], ...
                        phase.name);
                end
            end
            arr = calphad.data_model.constituent_array(constituents);
            if numel(arr) ~= numel(phase.constituents)
                error('calphad:NotEndmember', ...
                    'The constituent array does not match the sublattices of %s.', phase.name);
            end
            for s = 1:numel(arr)
                if numel(arr{s}) ~= 1 || ~strcmp(arr{s}{1}, phase.constituents{s}{1})
                    error('calphad:NotEndmember', ...
                        'The constituent array is not the end-member of phase %s.', phase.name);
                end
            end
            dG = 0;
        end
    end

    methods (Static, Access = private)
        function [value, d1, d2, ok] = evaluate(pieces, T, database, stack)
            value = NaN;
            d1 = NaN;
            d2 = NaN;
            ok = false;
            if ~isscalar(T) || ~isnumeric(T) || ~isreal(T)
                error('calphad:InvalidTemperature', ...
                    'T must be a real scalar temperature in kelvin.');
            end
            T = double(T);
            if ~isfinite(T) || T <= 0
                return
            end
            [piece, found] = calphad.gibbs.select_piece(pieces, T);
            if ~found
                return
            end
            if ~isempty(piece.coeff)
                [value, d1, d2] = calphad.gibbs.polynomial_derivatives(piece.coeff, T);
                ok = true;
                return
            end
            [value, d1, d2, ok] = calphad.gibbs.evaluate_expr(piece.expr, T, database, stack);
        end

        function [piece, found] = select_piece(pieces, T)
            pieces = calphad.gibbs.piece_list(pieces);
            found = false;
            piece = [];
            matches = [];
            for k = 1:numel(pieces)
                if pieces{k}.T_low <= T && T <= pieces{k}.T_high
                    matches(end + 1) = k; %#ok<AGROW>
                end
            end
            if isempty(matches)
                return
            end
            if numel(matches) == 1
                piece = pieces{matches};
                found = true;
                return
            end
            starters = [];
            for k = matches
                if pieces{k}.T_low == T
                    starters(end + 1) = k; %#ok<AGROW>
                end
            end
            if numel(starters) == 1
                piece = pieces{starters};
                found = true;
                return
            end
            error('calphad:Ambiguous', ...
                'Temperature %g K belongs to more than one piece.', T);
        end

        function pieces = piece_list(pieces)
            if iscell(pieces)
                pieces = pieces(:).';
                return
            end
            if isstruct(pieces)
                if isempty(pieces)
                    pieces = {};
                else
                    pieces = num2cell(pieces(:).');
                end
                return
            end
            error('calphad:InvalidRecord', 'Pieces must be piece records.');
        end

        function [value, d1, d2] = polynomial_derivatives(coeff, T)
            % G = a + b*T + c*T*ln(T) + d*T^2 + e*T^3 + f/T + g*T^7 + h*T^(-9)
            % dG/dT = b + c*ln(T) + c + 2*d*T + 3*e*T^2 - f/T^2 + 7*g*T^6 - 9*h*T^(-10)
            % d2G/dT2 = c/T + 2*d + 6*e*T + 2*f/T^3 + 42*g*T^5 + 90*h*T^(-11)
            coeff = double(coeff(:).');
            if numel(coeff) ~= 8 || any(~isfinite(coeff))
                error('calphad:InvalidRecord', ...
                    'SGTE coefficients must be eight finite numbers.');
            end
            a = coeff(1);
            b = coeff(2);
            c = coeff(3);
            d = coeff(4);
            e = coeff(5);
            f = coeff(6);
            g = coeff(7);
            h = coeff(8);
            ln_T = log(T);
            value = a + b * T + c * T * ln_T + d * T^2 + e * T^3 ...
                + f / T + g * T^7 + h * T^(-9);
            d1 = b + c * ln_T + c + 2 * d * T + 3 * e * T^2 ...
                - f / T^2 + 7 * g * T^6 - 9 * h * T^(-10);
            d2 = c / T + 2 * d + 6 * e * T + 2 * f / T^3 ...
                + 42 * g * T^5 + 90 * h * T^(-11);
        end

        function [value, d1, d2, ok] = evaluate_expr(expr, T, database, stack)
            switch expr.type
                case 'number'
                    value = expr.value;
                    d1 = 0;
                    d2 = 0;
                    ok = true;
                case 'T'
                    value = T;
                    d1 = 1;
                    d2 = 0;
                    ok = true;
                case 'lnT'
                    value = log(T);
                    d1 = 1 / T;
                    d2 = -1 / T^2;
                    ok = true;
                case 'neg'
                    [value, d1, d2, ok] = calphad.gibbs.evaluate_expr( ...
                        expr.arg, T, database, stack);
                    if ~ok
                        return
                    end
                    value = -value;
                    d1 = -d1;
                    d2 = -d2;
                case 'add'
                    [value, d1, d2, ok] = calphad.gibbs.combine_binary( ...
                        expr, T, database, stack, 'add');
                case 'sub'
                    [value, d1, d2, ok] = calphad.gibbs.combine_binary( ...
                        expr, T, database, stack, 'sub');
                case 'mul'
                    [value, d1, d2, ok] = calphad.gibbs.combine_binary( ...
                        expr, T, database, stack, 'mul');
                case 'div'
                    [value, d1, d2, ok] = calphad.gibbs.combine_binary( ...
                        expr, T, database, stack, 'div');
                case 'function'
                    [value, d1, d2, ok] = calphad.gibbs.evaluate_function( ...
                        expr.name, T, database, stack);
                otherwise
                    error('calphad:BadExpression', 'Unknown expression type "%s".', expr.type);
            end
        end

        function [value, d1, d2, ok] = combine_binary(expr, T, database, stack, op)
            value = NaN;
            d1 = NaN;
            d2 = NaN;
            ok = false;
            [v1, a1, b1, ok1] = calphad.gibbs.evaluate_expr(expr.left, T, database, stack);
            [v2, a2, b2, ok2] = calphad.gibbs.evaluate_expr(expr.right, T, database, stack);
            if ~ok1 || ~ok2
                return
            end
            switch op
                case 'add'
                    value = v1 + v2;
                    d1 = a1 + a2;
                    d2 = b1 + b2;
                case 'sub'
                    value = v1 - v2;
                    d1 = a1 - a2;
                    d2 = b1 - b2;
                case 'mul'
                    value = v1 * v2;
                    d1 = a1 * v2 + v1 * a2;
                    d2 = b1 * v2 + 2 * a1 * a2 + v1 * b2;
                case 'div'
                    if v2 == 0
                        return
                    end
                    numer = a1 * v2 - v1 * a2;
                    value = v1 / v2;
                    d1 = numer / v2^2;
                    d2 = (b1 * v2 - v1 * b2) / v2^2 - 2 * numer * a2 / v2^3;
                otherwise
                    error('calphad:BadExpression', 'Unknown binary operation.');
            end
            ok = true;
        end

        function [value, d1, d2, ok] = evaluate_function(name, T, database, stack)
            value = NaN;
            d1 = NaN;
            d2 = NaN;
            ok = false;
            if isempty(database)
                error('calphad:NeedDatabase', ...
                    'Evaluating function %s requires the database argument.', name);
            end
            if ~isempty(stack) && any(strcmp(stack, name))
                error('calphad:Cycle', 'Function %s refers to itself.', name);
            end
            fun = calphad.data_model.find_function(database, name);
            [value, d1, d2, ok] = calphad.gibbs.evaluate( ...
                fun.pieces, T, database, [stack, {name}]);
        end

        function [value, d1, d2, ok] = ghser_derivatives(database, element, T)
            element = calphad.gibbs.resolve_element(database, element);
            name = ['GHSER', element.symbol];
            fun = calphad.data_model.find_function(database, name);
            [value, d1, d2, ok] = calphad.gibbs.evaluate(fun.pieces, T, database, {name});
        end

        function [value, d1, d2, ok] = lattice_derivatives(database, element, phase, T)
            value = NaN;
            d1 = NaN;
            d2 = NaN;
            ok = false;
            element = calphad.gibbs.resolve_element(database, element);
            phase = calphad.data_model.find_phase(database, phase);
            if numel(phase.constituents) ~= 1
                error('calphad:NotUnary', ...
                    'Lattice stability is defined for one sublattice.');
            end
            if ~any(strcmp(phase.constituents{1}, element.symbol))
                error('calphad:InvalidRecord', ...
                    'Phase %s does not list element %s.', phase.name, element.symbol);
            end
            [g, dg, d2g, ok] = calphad.gibbs.ghser_derivatives(database, element, T);
            if ~ok
                value = NaN;
                d1 = NaN;
                d2 = NaN;
                return
            end
            if strcmp(phase.name, element.stable_phase)
                value = 0;
                d1 = 0;
                d2 = 0;
                return
            end
            [G, dG, d2G, ok] = calphad.gibbs.endmember_derivatives( ...
                database, phase, {{element.symbol}}, T);
            if ~ok
                value = NaN;
                d1 = NaN;
                d2 = NaN;
                return
            end
            value = G - g;
            d1 = dG - dg;
            d2 = d2G - d2g;
        end

        function [value, d1, d2, ok] = endmember_derivatives(database, phase, constituents, T)
            if isstruct(phase)
                phase_name = phase.name;
            else
                phase_name = phase;
            end
            parameter = calphad.data_model.find_parameter( ...
                database, 'G', phase_name, constituents, 0);
            [value, d1, d2, ok] = calphad.gibbs.evaluate( ...
                parameter.pieces, T, database, {});
        end

        function element = resolve_element(database, element)
            if isstruct(element)
                element = element.symbol;
            end
            element = calphad.data_model.find_element(database, element);
        end
    end
end
