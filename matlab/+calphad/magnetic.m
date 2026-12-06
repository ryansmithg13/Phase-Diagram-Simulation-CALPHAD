classdef magnetic
%MAGNETIC Inden-Hillert-Jarl Gibbs energy for BCC, p = 0.4.
%   G_mag = R*T*ln(beta+1)*g(T/Tc). The structure factor p = 0.4 is the
%   BCC value. The polynomials are the Hillert-Jarl truncation of Inden's
%   magnetic heat capacity, as written by W. Xiong, Q. Chen, P. A. Korzhavyi,
%   and M. Selleby, "An improved magnetic model for thermodynamic modeling"
%   (open manuscript, equations 4-6):
%   https://wxiong.weebly.com/uploads/8/1/7/7/8177940/2012xiong-calpha-d-12-00033.pdf
%   and by the open account in Materials 15 (2022) 7648, equations 2-4,
%   DOI 10.3390/ma15217648, which states p = 0.4 for BCC.
%
%   For tau = T/Tc <= 1,
%     g = 1 - (1/A)*[79/(140*p*tau) + (474/497)*(1/p-1)
%                    *(tau^3/6 + tau^9/135 + tau^15/600)]
%   and for tau > 1,
%     g = -(1/A)*(tau^-5/10 + tau^-15/315 + tau^-25/1500)
%   with A = 518/1125 + (11692/15975)*(1/p-1).
%
%   A negative Curie temperature is a Neel temperature. BCC databases set
%   the antiferromagnetic factor to -1 (Gohring supplementary TDB:
%   MAGNETIC -1.0 0.4), so the value used below is Tc/(-1). A negative
%   summed Bohr magneton is likewise replaced by its absolute value before
%   ln(beta+1). Tc and beta are the composition polynomials of the TC and
%   BMAGN parameters: an end-member is the product of its site fractions,
%   and a pair is the Redlich-Kister product, including spectators.
%   This is the BCC model only. Fcc, hcp, and cementite in the source files
%   use p = 0.28 and are not evaluated here.

    properties (Constant)
        P_BCC = 0.4
        AFM_BCC = -1
    end

    methods (Static)
        function out = ihj_bcc(T, Tc, beta)
        %IHJ_BCC Magnetic Gibbs energy and dG/dT at fixed Tc and beta.
        %   Tc and beta are already the summed composition polynomials.
        %   dG/dT holds those two quantities fixed. out.Tc and out.beta are
        %   the values after the BCC antiferromagnetic sign conversion.
            [T, tok] = calphad.magnetic.temperature_ok(T);
            Tc = calphad.magnetic.one_real(Tc, 'Tc');
            beta = calphad.magnetic.one_real(beta, 'beta');
            out = calphad.magnetic.empty_point(Tc, beta);
            if ~tok
                return
            end
            [G, dGdT, Tc_used, beta_used] = calphad.magnetic.evaluate_ihj( ...
                T, Tc, beta, calphad.magnetic.P_BCC, calphad.magnetic.AFM_BCC);
            out.ok = true;
            out.Tc = Tc_used;
            out.beta = beta_used;
            out.G = G;
            out.dGdT = dGdT;
        end

        function out = ihj(T, Tc, beta, p, afm_factor)
        %IHJ Hillert-Jarl energy for a stated structure factor and AFM factor.
        %   p = 0.4 is BCC. p = 0.28 is the value Dinsdale prints for the
        %   other common structures, and the value on the cementite and fcc
        %   lines of the Gohring supplementary file. A negative Tc is divided
        %   by afm_factor. A negative beta is replaced by its absolute value.
            [T, tok] = calphad.magnetic.temperature_ok(T);
            Tc = calphad.magnetic.one_real(Tc, 'Tc');
            beta = calphad.magnetic.one_real(beta, 'beta');
            p = calphad.magnetic.one_real(p, 'p');
            afm_factor = calphad.magnetic.one_real(afm_factor, 'afm_factor');
            if p <= 0 || afm_factor == 0
                error('calphad:InvalidRecord', 'p must be positive and the AFM factor nonzero.');
            end
            out = calphad.magnetic.structure_point(Tc, beta, p, afm_factor);
            if ~tok
                return
            end
            [G, dGdT, Tc_used, beta_used] = calphad.magnetic.evaluate_ihj(T, Tc, beta, p, afm_factor);
            out.ok = true;
            out.Tc = Tc_used;
            out.beta = beta_used;
            out.G = G;
            out.dGdT = dGdT;
        end

        function out = bcc_gibbs(database, phase, site_fractions, T)
        %BCC_GIBBS Hillert-Jarl energy of one BCC phase at a constitution.
        %   TC and BMAGN parameters are read from the database. A phase
        %   with none of them has zero magnetic energy. out.ok is false
        %   outside a stored piece; the polynomials are not extrapolated.
            phase = calphad.magnetic.resolve_phase(database, phase);
            y = calphad.magnetic.phase_fractions(phase, site_fractions);
            [T, tok] = calphad.magnetic.temperature_ok(T);
            [Tc, ~, tc_ok] = calphad.magnetic.sum_kind(database, phase, y, T, 'TC');
            [beta, ~, beta_ok] = calphad.magnetic.sum_kind(database, phase, y, T, 'BMAGN');
            out = calphad.magnetic.empty_point(Tc, beta);
            if ~tok || ~tc_ok || ~beta_ok
                out.Tc_raw = NaN;
                out.beta_raw = NaN;
                return
            end
            [G, dGdT, Tc_used, beta_used] = calphad.magnetic.evaluate_ihj( ...
                T, Tc, beta, calphad.magnetic.P_BCC, calphad.magnetic.AFM_BCC);
            out.ok = true;
            out.Tc_raw = Tc;
            out.beta_raw = beta;
            out.Tc = Tc_used;
            out.beta = beta_used;
            out.G = G;
            out.dGdT = dGdT;
        end

        function out = phase_gibbs(database, phase, site_fractions, T, p, afm_factor)
        %PHASE_GIBBS Hillert-Jarl energy for one phase and one structure factor.
        %   p and afm_factor are the TYPE_DEFINITION values for that phase.
        %   BCC is p = 0.4 and afm_factor = -1. Cementite and fcc in the
        %   Gohring file are p = 0.28 and afm_factor = -3.
            out = calphad.magnetic.structured_gibbs( ...
                database, phase, site_fractions, T, p, afm_factor);
        end

        function out = cementite_gibbs(database, phase, site_fractions, T)
        %CEMENTITE_GIBBS Hillert-Jarl energy with p = 0.28 and AFM factor -3.
        %   Those two constants are the CEMENTITE_D011 line
        %   MAGNETIC -3.0 0.28 in the Gohring supplementary TDB. They are
        %   not the BCC values.
            out = calphad.magnetic.structured_gibbs( ...
                database, phase, site_fractions, T, 0.28, -3);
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

        function value = one_real(value, label)
            if ~isscalar(value) || ~isnumeric(value) || ~isreal(value) || ~isfinite(value)
                error('calphad:InvalidRecord', '%s must be a finite real scalar.', label);
            end
            value = double(value);
        end

        function out = empty_point(Tc, beta)
            out.ok = false;
            out.p = calphad.magnetic.P_BCC;
            out.afm_factor = calphad.magnetic.AFM_BCC;
            out.Tc_raw = Tc;
            out.beta_raw = beta;
            out.Tc = NaN;
            out.beta = NaN;
            out.G = NaN;
            out.dGdT = NaN;
        end

        function out = structured_gibbs(database, phase, site_fractions, T, p, afm_factor)
            phase = calphad.magnetic.resolve_phase(database, phase);
            y = calphad.magnetic.phase_fractions(phase, site_fractions);
            [T, tok] = calphad.magnetic.temperature_ok(T);
            [Tc, ~, tc_ok] = calphad.magnetic.sum_kind(database, phase, y, T, 'TC');
            [beta, ~, beta_ok] = calphad.magnetic.sum_kind(database, phase, y, T, 'BMAGN');
            out = calphad.magnetic.structure_point(Tc, beta, p, afm_factor);
            if ~tok || ~tc_ok || ~beta_ok
                out.Tc_raw = NaN;
                out.beta_raw = NaN;
                return
            end
            [G, dGdT, Tc_used, beta_used] = calphad.magnetic.evaluate_ihj( ...
                T, Tc, beta, p, afm_factor);
            out.ok = true;
            out.Tc_raw = Tc;
            out.beta_raw = beta;
            out.Tc = Tc_used;
            out.beta = beta_used;
            out.G = G;
            out.dGdT = dGdT;
        end

        function out = structure_point(Tc, beta, p, afm_factor)
            out.ok = false;
            out.p = p;
            out.afm_factor = afm_factor;
            out.Tc_raw = Tc;
            out.beta_raw = beta;
            out.Tc = NaN;
            out.beta = NaN;
            out.G = NaN;
            out.dGdT = NaN;
        end

        function [G, dGdT, Tc, beta] = evaluate_ihj(T, Tc, beta, p, afm_factor)
            if Tc < 0
                Tc = Tc / afm_factor;
            end
            if beta < 0
                beta = -beta;
            end
            if Tc == 0 || beta == 0
                G = 0;
                dGdT = 0;
                return
            end
            tau = T / Tc;
            [g, dg_dtau] = calphad.magnetic.g_function(tau, p);
            ln_term = log(beta + 1);
            R = calphad.data_model.R;
            G = R * T * ln_term * g;
            dGdT = R * ln_term * (g + tau * dg_dtau);
        end

        function [g, dg_dtau] = g_function(tau, p)
            A = 518 / 1125 + (11692 / 15975) * (1 / p - 1);
            scale = 1 / A;
            short_range = (474 / 497) * (1 / p - 1);
            if tau <= 1
                series = 79 / (140 * p * tau) + short_range * ( ...
                    tau^3 / 6 + tau^9 / 135 + tau^15 / 600);
                g = 1 - scale * series;
                dseries = -79 / (140 * p * tau^2) + short_range * ( ...
                    tau^2 / 2 + tau^8 / 15 + tau^14 / 40);
                dg_dtau = -scale * dseries;
            else
                series = tau^(-5) / 10 + tau^(-15) / 315 + tau^(-25) / 1500;
                g = -scale * series;
                dseries = -0.5 * tau^(-6) - (1 / 21) * tau^(-16) - (1 / 60) * tau^(-26);
                dg_dtau = -scale * dseries;
            end
        end

        function phase = resolve_phase(database, phase)
            if ischar(phase) || (isstring(phase) && isscalar(phase))
                phase = calphad.data_model.find_phase(database, phase);
            elseif ~isstruct(phase) || ~isscalar(phase) || ~isfield(phase, 'constituents')
                error('calphad:InvalidRecord', 'Phase must be a name or a phase record.');
            end
        end

        function y = phase_fractions(phase, site_fractions)
            if isnumeric(site_fractions)
                if numel(phase.constituents) ~= 1
                    error('calphad:InvalidSiteFraction', ...
                        'Phase %s needs one site-fraction list per sublattice.', phase.name);
                end
                site_fractions = {site_fractions};
            end
            if ~iscell(site_fractions) || numel(site_fractions) ~= numel(phase.constituents)
                error('calphad:InvalidSiteFraction', ...
                    'Phase %s has %d sublattices and received %d site-fraction lists.', ...
                    phase.name, numel(phase.constituents), numel(site_fractions));
            end
            y = cell(1, numel(site_fractions));
            for s = 1:numel(site_fractions)
                column = site_fractions{s};
                if ~isnumeric(column) || ~isreal(column) || ~isvector(column)
                    error('calphad:InvalidSiteFraction', ...
                        'Site fractions must be real vectors.');
                end
                column = double(column(:));
                if numel(column) ~= numel(phase.constituents{s}) || any(~isfinite(column)) || any(column < 0)
                    error('calphad:InvalidSiteFraction', ...
                        'Phase %s sublattice %d has %d constituents.', ...
                        phase.name, s, numel(phase.constituents{s}));
                end
                y{s} = column;
            end
        end

        function [value, dT, ok] = sum_kind(database, phase, y, T, kind)
            value = 0;
            dT = 0;
            ok = true;
            if ~isfield(database, 'parameters') || isempty(database.parameters)
                return
            end
            for k = 1:numel(database.parameters)
                parameter = database.parameters(k);
                if ~strcmp(parameter.kind, kind) || ~strcmp(parameter.phase, phase.name)
                    continue
                end
                [parameter_value, in_range] = calphad.gibbs.eval_pieces(parameter.pieces, T, database);
                if ~in_range
                    value = NaN;
                    dT = NaN;
                    ok = false;
                    return
                end
                [slope, slope_ok] = calphad.gibbs.eval_pieces_dT(parameter.pieces, T, database);
                if ~slope_ok
                    value = NaN;
                    dT = NaN;
                    ok = false;
                    return
                end
                weight = calphad.magnetic.composition_weight(parameter, phase, y);
                value = value + weight * parameter_value;
                dT = dT + weight * slope;
            end
        end

        function weight = composition_weight(parameter, phase, y)
            counts = zeros(1, numel(parameter.constituent_array));
            for s = 1:numel(counts)
                counts(s) = numel(parameter.constituent_array{s});
            end
            mixing_sites = find(counts > 1);
            if isempty(mixing_sites)
                if parameter.degree ~= 0
                    error('calphad:InvalidRecord', ...
                        'An end-member magnetic parameter has degree 0.');
                end
                weight = calphad.magnetic.spectator_product(parameter, phase, y, []);
                return
            end
            if numel(mixing_sites) ~= 1
                error('calphad:NotSubstitutional', ...
                    'Magnetic parameters on %s do not cross two mixing sublattices.', phase.name);
            end
            site = mixing_sites(1);
            names = parameter.constituent_array{site};
            if numel(names) ~= 2
                error('calphad:NotSubstitutional', ...
                    'This BCC magnetic step evaluates end-members and binary pairs.');
            end
            first = calphad.magnetic.constituent_index(phase, site, names{1});
            second = calphad.magnetic.constituent_index(phase, site, names{2});
            yi = y{site}(first);
            yj = y{site}(second);
            difference = yi - yj;
            power = 1;
            for k = 1:parameter.degree
                power = power * difference;
            end
            weight = yi * yj * power * calphad.magnetic.spectator_product(parameter, phase, y, site);
        end

        function weight = spectator_product(parameter, phase, y, skip_site)
            weight = 1;
            for s = 1:numel(parameter.constituent_array)
                if ~isempty(skip_site) && s == skip_site
                    continue
                end
                if numel(parameter.constituent_array{s}) ~= 1
                    error('calphad:NotSubstitutional', ...
                        'A spectator sublattice names one constituent.');
                end
                index = calphad.magnetic.constituent_index( ...
                    phase, s, parameter.constituent_array{s}{1});
                weight = weight * y{s}(index);
            end
        end

        function index = constituent_index(phase, site, name)
            index = find(strcmp(phase.constituents{site}, name), 1);
            if isempty(index)
                error('calphad:InvalidRecord', ...
                    'Species %s is not on %s sublattice %d.', name, phase.name, site);
            end
        end
    end
end
