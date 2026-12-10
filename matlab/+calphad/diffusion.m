classdef diffusion
%DIFFUSION One-dimensional diffusion from chemical-potential gradients.
%   The flux is the DICTRA form: mobility times the thermodynamic factor,
%   which is the chain rule from J = -M * y * (1-y) * a * d(mu)/dz in the
%   substitutional frame. Fick's second law is integrated by backward Euler
%   on a moving finite-difference grid, with a time step that keeps the
%   alpha-gamma interface inside a fraction of one spacing. Local
%   equilibrium on that interface is the binary tie-line of the assessed
%   Gibbs energy.
%
%   Carbon mobilities are the expressions printed by Zhang, Zheng, and Li,
%   Acta Metall. Sin. 52 (2016) 1449-1458, equation (15),
%   https://doi.org/10.11900/0412.1961.2015.00651
%   They attribute those expressions to Loginova, Agren, and Amberg,
%   Acta Mater. 52 (2004) 4055. The austenite prefactor and the exponent
%   (17767 - 26436*y) are the same numbers Seo prints for Agren's chemical
%   diffusivity of carbon in austenite (thesis, POSTECH, 2014, eq. 5,
%   http://www.phase-trans.msm.cam.ac.uk/2014/thesis_Seo_2014.pdf).
%   Seo's prefactor is 4.53e-7 m^2/s; Zhang prints 4.529e-7 m^2/s on the
%   mobility. This file uses 4.529e-7.
%
%   The ferrite factor 14.985, with 2/pi, 2e-6, 10115, 0.5898, and 15309,
%   is the expression in that same equation (15). A lecture slide that
%   quotes Agren (beche07.pdf) prints the same ferrite diffusivity.
%
%   Substitutional tracer diffusivities are separate catalog entries.
%   Raabe, Computational Materials Science (1998), material-constants
%   table (author-posted PDF), gives one Arrhenius pair and the lattice.
%   Neumann and Toelle (1986, 1990), as compiled by Kraftmakher on
%   http://dtrinkle.matse.illinois.edu/MatSE584/kap_3/illustr/t3_2_1.html
%   give two exponentials and do not name the lattice. Sources that were
%   not readable are listed by sources_not_read.

    methods (Static)
        function M = carbon_mobility(phase, y_carbon, T)
        %CARBON_MOBILITY Atomic mobility of C, m^2*mol/(J*s).
        %   y_carbon is the interstitial site fraction. FCC uses that site
        %   fraction as u_C because austenite has one interstitial site.
            R = calphad.data_model.R;
            phase = upper(strtrim(char(phase)));
            y_carbon = double(y_carbon);
            if strcmp(phase, 'FCC_A1')
                exponent = -(1 ./ T - 2.221e-4) .* (17767 - 26436 .* y_carbon);
                rt_m = 4.529e-7 .* exp(exponent);
            elseif strcmp(phase, 'BCC_A2')
                magnetic = exp(0.5898 .* (1 + (2 / pi) .* atan(14.985 - 15309 ./ T)));
                rt_m = 2e-6 .* exp(-10115 ./ T) .* magnetic;
            else
                M = nan(size(y_carbon));
                return
            end
            M = rt_m ./ (R .* T);
        end

        function [factor, mu, dmu_dy] = thermodynamic_factor(database, phase, y_carbon, T)
        %THERMODYNAMIC_FACTOR y*(1-y)*d(mu_C)/dy, in J/mol.
        %   mu_C = (1/a) * dG_formula/dy from constitution_energy, so the
        %   factor is the derivative that turns a mobility into Agren's
        %   chemical diffusivity. For an ideal interstitial solution the
        %   factor is R*T.
            [mu, dmu_dy] = calphad.diffusion.carbon_potential(database, phase, y_carbon, T);
            factor = y_carbon .* (1 - y_carbon) .* dmu_dy;
        end

        function D = chemical_diffusivity(database, phase, y_carbon, T)
        %CHEMICAL_DIFFUSIVITY D = M * y*(1-y)*d(mu)/dy, in m^2/s.
            M = calphad.diffusion.carbon_mobility(phase, y_carbon, T);
            factor = calphad.diffusion.thermodynamic_factor(database, phase, y_carbon, T);
            D = M .* factor;
        end

        function J = potential_flux(phase, y_carbon, M, dmu_dz, site_ratio)
        %POTENTIAL_FLUX Substitutional-frame flux, per mole of metal.
        %   J_u = -a * y * (1-y) * M * d(mu)/dz. Dividing by the molar
        %   volume would give moles per area per time. The site ratio a
        %   converts the site-fraction mobility product into a derivative
        %   with respect to u = a*y, and cancels again when J_u = -D*du/dz
        %   with D = M*y*(1-y)*d(mu)/dy.
            if nargin < 5
                site_ratio = 1;
            end
            J = -site_ratio .* y_carbon .* (1 - y_carbon) .* M .* dmu_dz;
        end

        function D = tracer_diffusivity(element, phase, T)
        %TRACER_DIFFUSIVITY Raabe's Arrhenius tracer diffusivity, m^2/s.
        %   The table names the lattice. A phase he does not list returns NaN.
            entry = calphad.diffusion.find_raabe(element, phase);
            if isempty(entry)
                D = NaN;
                return
            end
            D = calphad.diffusion.arrhenius(entry.D0_m2s, entry.Q_eV, T);
        end

        function D = neumann_tracer(element, T)
        %NEUMANN_TRACER Two-exponential tracer diffusivity, m^2/s.
        %   Neumann and Toelle as compiled by Kraftmakher. The page does
        %   not name bcc or fcc, so this is not tagged with a phase.
            entry = calphad.diffusion.find_neumann(element);
            if isempty(entry)
                D = NaN;
                return
            end
            D = calphad.diffusion.arrhenius(entry.D0_m2s, entry.Q_eV, T) ...
                + calphad.diffusion.arrhenius(entry.D0_2_m2s, entry.Q2_eV, T);
        end

        function M = tracer_mobility(D_tracer, T)
        %TRACER_MOBILITY Einstein relation M = D*/(R*T) for a tracer diffusivity.
            M = D_tracer ./ (calphad.data_model.R .* T);
        end

        function catalog = diffusivity_catalog()
        %DIFFUSIVITY_CATALOG Every number stored, with the page it was read from.
            catalog = [ ...
                calphad.diffusion.carbon_entry('C', 'FCC_A1') ...
                calphad.diffusion.carbon_entry('C', 'BCC_A2') ...
                calphad.diffusion.raabe_entries() ...
                calphad.diffusion.neumann_entries()];
        end

        function lines = sources_not_read()
        %SOURCES_NOT_READ Papers and databases opened or named, without usable numbers.
            lines = { ...
                'J. Agren, Scripta Metallurgica 20 (1986) 1507-1510, DOI 10.1016/0036-9748(86)90384-4. The austenite formula is used only as reprinted by Zhang et al. (2016) and by Seo (2014).' ...
                'J. Agren, Acta Metallurgica 30 (1982) 841-851, DOI 10.1016/0001-6160(82)90082-7. Not readable; ferrite numbers come from the Zhang reprint and the Bechet slides.' ...
                'I. Loginova, J. Agren, and G. Amberg, Acta Materialia 52 (2004) 4055-4063, DOI 10.1016/j.actamat.2004.05.033. Zhang et al. cite it for equation (15); the article itself was not readable.' ...
                'B. Jonsson, Z. Metallkd. 83 (1992) 349-355 and 85 (1994) 502-509. Standard Fe, Cr, Ni, and C mobility assessments. Publisher pages did not include the parameter tables.' ...
                'G. Neumann and C. Tuijn, Self-diffusion and Impurity Diffusion in Pure Metals (2008), and the 1986/1990 Neumann and Toelle papers. Only Kraftmakher''s two-exponential compilation of the 1986/1990 fit was readable, not the books or the impurity tables.' ...
                'NIMS Kakusan diffusion database, https://diffusion.nims.go.jp/. Registration is required and bulk download is prohibited. No rows were read.' ...
                'NIST self-diffusion page https://www.ctcms.nist.gov/~gkl/overview.html. The HTML lists elements and does not print D0 or Q.' ...
                'Thermo-Calc MOB2 brochure. It names assessed systems and does not print mobilities.' ...
                'Smithells Metals Reference Book. An Iowa State lecture cites it, but the extracted table was not legible, so those numbers are not used.' ...
                'No readable source gave Fe in fcc, C in cementite or liquid, or impurity diffusivities of Ag, Cu, Au, Cr, Ni, or Mo in iron.'};
        end

        function result = fe_c_segregation(database, T, x_alloy, length_m, n_alpha, n_gamma, t_final, snapshot_times)
        %FE_C_SEGREGATION Carbon diffusion with a moving alpha-gamma interface.
        %   The bar is ferrite on the left and austenite on the right.
        %   Interface compositions are the assessed tie-line at T. The
        %   initial austenite is uniform at x_alloy, inside the two-phase field.
        %   snapshot_times, in seconds, are states stored on result.frames.
        %   A zero time is the initial step. Positive times are hit exactly
        %   by shortening the step that would pass them.
            if nargin < 2 || isempty(T)
                T = 1050;
            end
            if nargin < 3 || isempty(x_alloy)
                x_alloy = 0.01;
            end
            if nargin < 4 || isempty(length_m)
                length_m = 150e-6;
            end
            if nargin < 5 || isempty(n_alpha)
                n_alpha = 25;
            end
            if nargin < 6 || isempty(n_gamma)
                n_gamma = 61;
            end
            if nargin < 7 || isempty(t_final)
                t_final = 800;
            end
            if nargin < 1 || isempty(database)
                database = fe_c_assessed();
            end
            if nargin < 8 || isempty(snapshot_times)
                snapshot_times = [];
            end
            snapshot_times = sort(double(snapshot_times(:).'));
            tie = calphad.diffusion.alpha_gamma_tie(database, T, x_alloy);
            u_alpha = calphad.diffusion.x_to_u(tie.x_alpha);
            u_gamma = calphad.diffusion.x_to_u(tie.x_gamma);
            u_alloy = calphad.diffusion.x_to_u(x_alloy);
            s = 0.12 * length_m;
            u_a = u_alpha * ones(n_alpha, 1);
            u_g = u_alloy * ones(n_gamma, 1);
            u_g(1) = u_gamma;
            tables.alpha = calphad.diffusion.diffusivity_table(database, 'BCC_A2', T, max(u_alpha * 5, 1e-3));
            tables.gamma = calphad.diffusion.diffusivity_table(database, 'FCC_A1', T, max(u_gamma * 1.5, u_alloy * 2));
            u_initial_step = calphad.diffusion.step_profile(s, length_m, n_alpha, n_gamma, u_alpha, u_alloy);
            carbon0 = calphad.diffusion.carbon_inventory(s, length_m, u_a, u_g);
            frames = calphad.diffusion.empty_frames();
            if any(abs(snapshot_times) <= 1e-12)
                frames(end + 1) = calphad.diffusion.pack_frame( ...
                    0, s, length_m, u_alpha * ones(n_alpha, 1), u_alloy * ones(n_gamma, 1));
            end
            pending = snapshot_times(snapshot_times > 1e-12 & snapshot_times < t_final - 1e-9);
            t = 0;
            max_cfl = 0;
            max_explicit_ratio = 0;
            steps = 0;
            while t < t_final - 1e-12
                h_a = s / (n_alpha - 1);
                h_g = (length_m - s) / (n_gamma - 1);
                [J_a, J_g, D_a_face, D_g_face] = calphad.diffusion.interface_fluxes( ...
                    u_a, u_g, h_a, h_g, tables);
                v = (J_g - J_a) / (u_gamma - u_alpha);
                explicit_dt = 0.5 * min(h_a, h_g)^2 / max([D_a_face, D_g_face, 1e-30]);
                dt = t_final - t;
                if ~isempty(pending)
                    dt = min(dt, pending(1) - t);
                end
                if abs(v) > 0
                    dt = min(dt, 0.2 * min(h_a, h_g) / abs(v));
                end
                dt = min(dt, 2);
                if dt <= 0
                    break
                end
                max_cfl = max(max_cfl, abs(v) * dt / min(h_a, h_g));
                max_explicit_ratio = max(max_explicit_ratio, dt / explicit_dt);
                u_a = calphad.diffusion.advance_side(u_a, h_a, dt, v, true, tables.alpha, u_alpha);
                u_g = calphad.diffusion.advance_side(u_g, h_g, dt, v, false, tables.gamma, u_gamma);
                s = min(length_m * 0.98, max(length_m * 0.02, s + v * dt));
                t = t + dt;
                steps = steps + 1;
                while ~isempty(pending) && t >= pending(1) - 1e-9
                    frames(end + 1) = calphad.diffusion.pack_frame(t, s, length_m, u_a, u_g); %#ok<AGROW>
                    pending = pending(2:end);
                end
                if s <= length_m * 0.021 || s >= length_m * 0.979
                    break
                end
            end
            z_a = linspace(0, s, n_alpha).';
            z_g = linspace(s, length_m, n_gamma).';
            result.T = T;
            result.x_alloy = x_alloy;
            result.x_alpha = tie.x_alpha;
            result.x_gamma = tie.x_gamma;
            result.length_m = length_m;
            result.s_initial = 0.12 * length_m;
            result.s_final = s;
            result.t = t;
            result.steps = steps;
            result.max_interface_cfl = max_cfl;
            result.max_explicit_ratio = max_explicit_ratio;
            result.z = [z_a; z_g];
            result.x_final = calphad.diffusion.u_to_x([u_a; u_g]);
            result.z_initial = u_initial_step.z;
            result.x_initial = calphad.diffusion.u_to_x(u_initial_step.u);
            if any(abs(snapshot_times - t_final) <= 1e-6) || isempty(snapshot_times)
                frames(end + 1) = calphad.diffusion.pack_frame(t, s, length_m, u_a, u_g); %#ok<AGROW>
            end
            result.frames = frames;
            result.carbon_initial = carbon0;
            result.carbon_final = calphad.diffusion.carbon_inventory(s, length_m, u_a, u_g);
            result.phase_edge = n_alpha;
            if exist('OCTAVE_VERSION', 'builtin')
                result.interpreter = ['GNU Octave ', OCTAVE_VERSION];
            else
                result.interpreter = ['MATLAB ', version];
            end
        end

        function tie = alpha_gamma_tie(database, T, x_alloy)
        %ALPHA_GAMMA_TIE Assessed bcc-fcc tie-line at one temperature.
            conditions = calphad.data_model.conditions_from_mole_fractions( ...
                T, {'FE', 'C'}, [1 - x_alloy, x_alloy]);
            solved = calphad.equilibrium.solve(database, conditions, {'BCC_A2', 'FCC_A1'}, ...
                calphad.data_model.solver_options('grid_n', 81));
            tie.T = T;
            tie.converged = solved.converged;
            tie.x_alpha = NaN;
            tie.x_gamma = NaN;
            for k = 1:numel(solved.phases)
                slot = find(strcmp(solved.phases(k).elements, 'C'), 1);
                if strcmp(solved.phases(k).phase, 'BCC_A2')
                    tie.x_alpha = solved.phases(k).x(slot);
                elseif strcmp(solved.phases(k).phase, 'FCC_A1')
                    tie.x_gamma = solved.phases(k).x(slot);
                end
            end
            if ~solved.converged || ~isfinite(tie.x_alpha) || ~isfinite(tie.x_gamma)
                error('calphad:Diffusion', ...
                    'BCC and FCC did not form a tie-line at %.6g K for x_C = %.6g.', T, x_alloy);
            end
        end
    end

    methods (Static, Access = private)
        function D = arrhenius(D0_m2s, Q_eV, T)
            k_B = 8.617333262145e-5;
            D = D0_m2s .* exp(-Q_eV ./ (k_B .* T));
        end

        function entry = carbon_entry(element, phase)
            entry.element = element;
            entry.phase = phase;
            entry.kind = 'carbon_mobility';
            entry.D0_m2s = NaN;
            entry.Q_eV = NaN;
            entry.D0_2_m2s = NaN;
            entry.Q2_eV = NaN;
            entry.lattice_named = true;
            if strcmp(phase, 'FCC_A1')
                entry.source = ['Zhang, Zheng, and Li, Acta Metall. Sin. 52 (2016) 1449, eq. (15): ' ...
                    'RT*M = 4.529e-7*exp(-(1/T-2.221e-4)*(17767-26436*u_C)) m^2/s. ' ...
                    'Same exponent and 4.53e-7 m^2/s in Seo, thesis, 2014, eq. (5).'];
            else
                entry.source = ['Zhang, Zheng, and Li, Acta Metall. Sin. 52 (2016) 1449, eq. (15): ' ...
                    'RT*M = 2e-6*exp(-10115/T)*exp(0.5898*(1+(2/pi)*atan(14.985-15309/T))) m^2/s.'];
            end
        end

        function entries = raabe_entries()
            raw = { ...
                'AG', 'FCC_A1', 0.400, 1.92; ...
                'AU', 'FCC_A1', 0.090, 1.81; ...
                'CU', 'FCC_A1', 0.200, 2.05; ...
                'CR', 'BCC_A2', 0.200, 3.19; ...
                'FE', 'BCC_A2', 5.800, 2.92; ...
                'MO', 'BCC_A2', 0.100, 4.01; ...
                'NI', 'FCC_A1', 1.300, 2.91};
            entries = repmat(calphad.diffusion.blank_entry(), 1, size(raw, 1));
            for k = 1:size(raw, 1)
                entries(k).element = raw{k, 1};
                entries(k).phase = raw{k, 2};
                entries(k).kind = 'raabe_arrhenius';
                entries(k).D0_m2s = raw{k, 3} * 1e-4;
                entries(k).Q_eV = raw{k, 4};
                entries(k).lattice_named = true;
                entries(k).source = ['D. Raabe, Computational Materials Science (1998), ' ...
                    'material-constants table: D0 = ', num2str(raw{k, 3}), ...
                    ' cm^2/s, Q = ', num2str(raw{k, 4}), ' eV, lattice ', raw{k, 2}, '.'];
            end
        end

        function entries = neumann_entries()
            raw = { ...
                'AG', 0.055, 1.77, 15.1, 2.35; ...
                'AU', 0.025, 1.70, 0.83, 2.20; ...
                'CU', 0.13, 2.05, 4.5, 2.46; ...
                'NI', 0.85, 2.87, 1350, 4.15; ...
                'MO', 0.13, 4.54, 140, 5.70};
            entries = repmat(calphad.diffusion.blank_entry(), 1, size(raw, 1));
            for k = 1:size(raw, 1)
                entries(k).element = raw{k, 1};
                entries(k).phase = 'unspecified';
                entries(k).kind = 'neumann_two_exp';
                entries(k).D0_m2s = raw{k, 2} * 1e-4;
                entries(k).Q_eV = raw{k, 3};
                entries(k).D0_2_m2s = raw{k, 4} * 1e-4;
                entries(k).Q2_eV = raw{k, 5};
                entries(k).lattice_named = false;
                entries(k).source = ['Neumann and Toelle (1986, 1990) as compiled by Kraftmakher, ' ...
                    'http://dtrinkle.matse.illinois.edu/MatSE584/kap_3/illustr/t3_2_1.html : ' ...
                    'D0 = ', num2str(raw{k, 2}), ' and ', num2str(raw{k, 4}), ...
                    ' cm^2/s, H = ', num2str(raw{k, 3}), ' and ', num2str(raw{k, 5}), ...
                    ' eV. The page does not name the lattice.'];
            end
        end

        function entry = blank_entry()
            entry.element = '';
            entry.phase = '';
            entry.kind = '';
            entry.D0_m2s = NaN;
            entry.Q_eV = NaN;
            entry.D0_2_m2s = NaN;
            entry.Q2_eV = NaN;
            entry.lattice_named = false;
            entry.source = '';
        end

        function entry = find_raabe(element, phase)
            element = upper(strtrim(char(element)));
            phase = upper(strtrim(char(phase)));
            entries = calphad.diffusion.raabe_entries();
            entry = [];
            for k = 1:numel(entries)
                if strcmp(entries(k).element, element) && strcmp(entries(k).phase, phase)
                    entry = entries(k);
                    return
                end
            end
        end

        function entry = find_neumann(element)
            element = upper(strtrim(char(element)));
            entries = calphad.diffusion.neumann_entries();
            entry = [];
            for k = 1:numel(entries)
                if strcmp(entries(k).element, element)
                    entry = entries(k);
                    return
                end
            end
        end

        function [mu, dmu_dy] = carbon_potential(database, phase, y_carbon, T)
            y_carbon = double(y_carbon);
            mu = nan(size(y_carbon));
            dmu_dy = nan(size(y_carbon));
            for k = 1:numel(y_carbon)
                [mu(k), dmu_dy(k)] = calphad.diffusion.potential_one( ...
                    database, phase, y_carbon(k), T);
            end
        end

        function [mu, dmu_dy] = potential_one(database, phase, y_carbon, T)
            a = calphad.diffusion.site_ratio(database, phase);
            span = max(1e-8, 2e-3 * max(y_carbon, 1e-5));
            span = min(span, 0.2 * max(y_carbon, 1e-6));
            span = min(span, 0.2 * max(1 - y_carbon, 1e-6));
            y_lo = max(1e-12, y_carbon - span);
            y_hi = min(1 - 1e-12, y_carbon + span);
            G_lo = calphad.diffusion.formula_G(database, phase, y_lo, T);
            G_mid = calphad.diffusion.formula_G(database, phase, y_carbon, T);
            G_hi = calphad.diffusion.formula_G(database, phase, y_hi, T);
            dG_lo = (G_mid - G_lo) / (y_carbon - y_lo);
            dG_hi = (G_hi - G_mid) / (y_hi - y_carbon);
            dG = 0.5 * (dG_lo + dG_hi);
            mu = dG / a;
            dmu_dy = ((dG_hi - dG_lo) / a) / (0.5 * ((y_hi - y_carbon) + (y_carbon - y_lo)));
        end

        function G = formula_G(database, phase, y_carbon, T)
            point = calphad.equilibrium.constitution_energy( ...
                database, phase, calphad.diffusion.site_fractions(database, phase, y_carbon), T);
            if ~point.ok
                error('calphad:Diffusion', 'Gibbs energy failed for %s at y_C = %.6g.', phase, y_carbon);
            end
            G = point.G_formula;
        end

        function y = site_fractions(database, phase_name, y_carbon)
            phase = calphad.data_model.find_phase(database, phase_name);
            y = cell(1, numel(phase.constituents));
            for s = 1:numel(phase.constituents)
                column = zeros(numel(phase.constituents{s}), 1);
                column(1) = 1;
                y{s} = column;
            end
            slot = calphad.diffusion.interstitial_slot(phase);
            column = zeros(numel(phase.constituents{slot}), 1);
            carbon = find(strcmp(phase.constituents{slot}, 'C'), 1);
            column(carbon) = y_carbon;
            column(3 - carbon) = 1 - y_carbon;
            y{slot} = column;
        end

        function a = site_ratio(database, phase_name)
            phase = calphad.data_model.find_phase(database, phase_name);
            a = phase.site_ratios(calphad.diffusion.interstitial_slot(phase));
        end

        function slot = interstitial_slot(phase)
            slot = [];
            for s = 1:numel(phase.constituents)
                names = phase.constituents{s};
                if any(strcmp(names, 'C')) && any(strcmp(names, 'VA'))
                    slot = s;
                    return
                end
            end
            error('calphad:Diffusion', 'Phase %s has no (C,VA) sublattice.', phase.name);
        end

        function table = diffusivity_table(database, phase, T, u_max)
            a = calphad.diffusion.site_ratio(database, phase);
            y_max = min(0.2, u_max / a);
            y = logspace(-7, log10(y_max), 60).';
            G = zeros(size(y));
            for k = 1:numel(y)
                G(k) = calphad.diffusion.formula_G(database, phase, y(k), T);
            end
            dG = zeros(size(y));
            dG(1) = (G(2) - G(1)) / (y(2) - y(1));
            dG(end) = (G(end) - G(end - 1)) / (y(end) - y(end - 1));
            for k = 2:numel(y) - 1
                dG(k) = (G(k + 1) - G(k - 1)) / (y(k + 1) - y(k - 1));
            end
            mu = dG / a;
            dmu = zeros(size(y));
            dmu(1) = (mu(2) - mu(1)) / (y(2) - y(1));
            dmu(end) = (mu(end) - mu(end - 1)) / (y(end) - y(end - 1));
            for k = 2:numel(y) - 1
                dmu(k) = (mu(k + 1) - mu(k - 1)) / (y(k + 1) - y(k - 1));
            end
            factor = y .* (1 - y) .* dmu;
            M = calphad.diffusion.carbon_mobility(phase, y, T);
            table.phase = phase;
            table.u = a .* y;
            table.y = y;
            table.mu = mu;
            table.M = M;
            table.factor = factor;
            table.D = M .* factor;
            table.site_ratio = a;
        end

        function value = lookup(grid, samples, query)
            query = min(max(query, grid(1)), grid(end));
            value = interp1(grid, samples, query, 'linear');
        end

        function [J_a, J_g, D_a, D_g] = interface_fluxes(u_a, u_g, h_a, h_g, tables)
            D_a = calphad.diffusion.lookup(tables.alpha.u, tables.alpha.D, 0.5 * (u_a(end) + u_a(end - 1)));
            D_g = calphad.diffusion.lookup(tables.gamma.u, tables.gamma.D, 0.5 * (u_g(1) + u_g(2)));
            J_a = -D_a * (u_a(end) - u_a(end - 1)) / h_a;
            J_g = -D_g * (u_g(2) - u_g(1)) / h_g;
        end

        function u = advance_side(u, h, dt, v_interface, alpha_side, table, u_fixed)
            n = numel(u);
            m = n - 1;
            unknown = zeros(m, 1);
            if alpha_side
                unknown(:) = u(1:m);
                u(n) = u_fixed;
            else
                unknown(:) = u(2:n);
                u(1) = u_fixed;
            end
            D_face = zeros(n - 1, 1);
            for j = 1:n - 1
                D_face(j) = calphad.diffusion.lookup(table.u, table.D, 0.5 * (u(j) + u(j + 1)));
            end
            lower = zeros(m, 1);
            diag = zeros(m, 1);
            upper = zeros(m, 1);
            rhs = zeros(m, 1);
            for k = 1:m
                if alpha_side
                    node = k;
                    v_node = ((node - 1) / (n - 1)) * v_interface;
                    [du_dz, left_D, right_D, left_u, right_u, left_unknown, right_unknown] = ...
                        calphad.diffusion.alpha_stencil(k, m, u, u_fixed, h, D_face);
                else
                    node = k + 1;
                    xi = (node - 1) / (n - 1);
                    v_node = (1 - xi) * v_interface;
                    [du_dz, left_D, right_D, left_u, right_u, left_unknown, right_unknown] = ...
                        calphad.diffusion.gamma_stencil(k, m, u, u_fixed, h, D_face);
                end
                aL = dt * left_D / h^2;
                aR = dt * right_D / h^2;
                if calphad.diffusion.is_wall(alpha_side, k, m)
                    if alpha_side
                        aR = 2 * aR;
                        diag(k) = 1 + aR;
                        upper(k) = -aR;
                    else
                        aL = 2 * aL;
                        diag(k) = 1 + aL;
                        lower(k) = -aL;
                    end
                    rhs(k) = unknown(k) + dt * v_node * du_dz;
                else
                    diag(k) = 1 + aL + aR;
                    if left_unknown
                        lower(k) = -aL;
                    else
                        rhs(k) = aL * left_u;
                    end
                    if right_unknown
                        upper(k) = -aR;
                    else
                        rhs(k) = rhs(k) + aR * right_u;
                    end
                    rhs(k) = rhs(k) + unknown(k) + dt * v_node * du_dz;
                end
            end
            solved = calphad.diffusion.thomas(lower, diag, upper, rhs);
            if alpha_side
                u(1:m) = solved;
                u(n) = u_fixed;
            else
                u(1) = u_fixed;
                u(2:n) = solved;
            end
            u = max(u, 0);
        end

        function flag = is_wall(alpha_side, k, m)
            if alpha_side
                flag = k == 1;
            else
                flag = k == m;
            end
        end

        function [du_dz, left_D, right_D, left_u, right_u, left_unknown, right_unknown] = ...
                alpha_stencil(k, m, u, u_fixed, h, D_face)
            if k == 1
                du_dz = (u(2) - u(1)) / h;
                left_D = 0;
                right_D = D_face(1);
                left_u = u(1);
                right_u = u(2);
                left_unknown = false;
                right_unknown = true;
                return
            end
            left_D = D_face(k - 1);
            right_D = D_face(k);
            left_u = u(k - 1);
            left_unknown = true;
            if k == m
                right_u = u_fixed;
                right_unknown = false;
                du_dz = (u_fixed - u(k - 1)) / (2 * h);
            else
                right_u = u(k + 1);
                right_unknown = true;
                du_dz = (u(k + 1) - u(k - 1)) / (2 * h);
            end
        end

        function [du_dz, left_D, right_D, left_u, right_u, left_unknown, right_unknown] = ...
                gamma_stencil(k, m, u, u_fixed, h, D_face)
            node = k + 1;
            if k == m
                du_dz = (u(node) - u(node - 1)) / h;
                left_D = D_face(node - 1);
                right_D = 0;
                left_u = u(node - 1);
                right_u = u(node);
                left_unknown = true;
                right_unknown = false;
                return
            end
            left_D = D_face(node - 1);
            right_D = D_face(node);
            right_u = u(node + 1);
            right_unknown = true;
            if k == 1
                left_u = u_fixed;
                left_unknown = false;
                du_dz = (u(node + 1) - u_fixed) / (2 * h);
            else
                left_u = u(node - 1);
                left_unknown = true;
                du_dz = (u(node + 1) - u(node - 1)) / (2 * h);
            end
        end

        function u = thomas(lower, diag, upper, rhs)
            n = numel(diag);
            c = zeros(n, 1);
            d = zeros(n, 1);
            c(1) = upper(1) / diag(1);
            d(1) = rhs(1) / diag(1);
            for i = 2:n
                denom = diag(i) - lower(i) * c(i - 1);
                if i < n
                    c(i) = upper(i) / denom;
                end
                d(i) = (rhs(i) - lower(i) * d(i - 1)) / denom;
            end
            u = zeros(n, 1);
            u(n) = d(n);
            for i = n - 1:-1:1
                u(i) = d(i) - c(i) * u(i + 1);
            end
        end

        function frames = empty_frames()
            frames = struct('t', {}, 's', {}, 'z', {}, 'x', {});
        end

        function frame = pack_frame(t, s, length_m, u_a, u_g)
            frame.t = t;
            frame.s = s;
            frame.z = [linspace(0, s, numel(u_a)).'; linspace(s, length_m, numel(u_g)).'];
            frame.x = calphad.diffusion.u_to_x([u_a(:); u_g(:)]);
        end

        function profile = step_profile(s, length_m, n_alpha, n_gamma, u_alpha, u_alloy)
            z_a = linspace(0, s, n_alpha).';
            z_g = linspace(s, length_m, n_gamma).';
            profile.z = [z_a; z_g];
            profile.u = [u_alpha * ones(n_alpha, 1); u_alloy * ones(n_gamma, 1)];
        end

        function amount = carbon_inventory(s, length_m, u_a, u_g)
            z_a = linspace(0, s, numel(u_a)).';
            z_g = linspace(s, length_m, numel(u_g)).';
            amount = trapz(z_a, u_a) + trapz(z_g, u_g);
        end

        function u = x_to_u(x)
            u = x ./ (1 - x);
        end

        function x = u_to_x(u)
            x = u ./ (1 + u);
        end
    end
end
