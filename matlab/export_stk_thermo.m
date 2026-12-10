function export_stk_thermo(x_carbon, out_name)
%EXPORT_STK_THERMO Fe-C quantities the STK cooling model reads.
%   The default alloy is 0.40 wt% C. Pass an atom fraction and a file name
%   to write another alloy without replacing that table. Mole fractions use
%   the atomic weights 12.011 (C) and 55.845 (Fe). For each temperature the
%   file records the stable equilibrium, the metastable ferrite-austenite
%   tie-line, the austenite-cementite tie-line, the diffusionless and
%   parallel-tangent driving forces, and the carbon diffusivity in
%   austenite at the alloy composition.
%
%   Equilibrium is the lower convex hull on fe_c_assessed. Diffusivity
%   is calphad.diffusion.chemical_diffusivity.

    if exist('OCTAVE_VERSION', 'builtin')
        fprintf('Interpreter: GNU Octave %s\n', OCTAVE_VERSION);
    else
        fprintf('Interpreter: MATLAB %s\n', version);
    end
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    addpath(fullfile(here, 'examples'));
    database = fe_c_assessed();
    if nargin < 1 || isempty(x_carbon)
        x_carbon = mole_fraction_carbon(0.40);
    end
    if nargin < 2 || isempty(out_name)
        out_name = 'stk_thermo_fe04c.csv';
    end
    fprintf('Fe-C alloy: %.6f wt%% C, x_C = %.8g\n', weight_percent(x_carbon), x_carbon);
    temperatures = 600:25:1200;
    out = fullfile(here, 'examples', out_name);
    fid = fopen(out, 'w');
    fprintf(fid, ['T_K,x_alloy,G_fcc,G_bcc,dG_diffusionless,dG_nucleation,' ...
        'x_alpha_fg,x_gamma_fg,f_alpha_fg,x_alpha_eq,x_gamma_eq,x_cem_eq,' ...
        'f_alpha_eq,f_gamma_eq,f_cem_eq,x_gamma_cem,x_T0,x_T0p,D_gamma,phases_eq\n']);
    for T = temperatures
        [g_fcc, x_check] = g_atom(database, 'FCC_A1', x_carbon, T, 1);
        g_bcc = g_atom(database, 'BCC_A2', x_carbon, T, 3);
        dG = g_bcc - g_fcc;
        dGm = nucleation_gap(database, T, x_carbon);
        fg = tie_pair(database, T, x_carbon, {'BCC_A2', 'FCC_A1'});
        cem = tie_pair(database, T, x_carbon, {'FCC_A1', 'CEMENTITE_D011'});
        full = tie_pair(database, T, x_carbon, ...
            {'BCC_A2', 'FCC_A1', 'CEMENTITE_D011'});
        y_fcc = x_carbon / (1 - x_carbon);
        D = calphad.diffusion.chemical_diffusivity(database, 'FCC_A1', y_fcc, T);
        x_acm = cementite_tangent(database, T);
        x_t0 = composition_at_gap(database, T, 0);
        x_t0p = composition_at_gap(database, T, -400);
        fprintf(fid, ['%.2f,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,' ...
            '%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%s\n'], ...
            T, x_carbon, g_fcc, g_bcc, dG, dGm, ...
            fg.x_alpha, fg.x_gamma, fg.f_alpha, ...
            full.x_alpha, full.x_gamma, full.x_cem, ...
            full.f_alpha, full.f_gamma, full.f_cem, x_acm, x_t0, x_t0p, D, full.names);
        fprintf(['T=%g K  dG=%+.1f  dGm=%+.1f  f_a(fg)=%.3f  ' ...
            'eq %s  D=%.3e  x_fcc_check=%.5f\n'], ...
            T, dG, dGm, fg.f_alpha, full.names, D, x_check);
    end
    fclose(fid);
    fprintf('Wrote %s\n', out);
end

function x = mole_fraction_carbon(weight_percent)
    w = weight_percent / 100;
    n_c = w / 12.011;
    n_fe = (1 - w) / 55.845;
    x = n_c / (n_c + n_fe);
end

function weight = weight_percent(x_carbon)
    mass = x_carbon * 12.011 + (1 - x_carbon) * 55.845;
    weight = 100 * x_carbon * 12.011 / mass;
end

function [G, x_out] = g_atom(database, phase_name, x_carbon, T, site_ratio)
    y = x_carbon / (site_ratio * (1 - x_carbon));
    y = min(max(y, 1e-8), 0.2);
    point = calphad.equilibrium.constitution_energy( ...
        database, phase_name, site_fractions(y), T);
    if ~point.ok
        error('calphad:InvalidRecord', 'No Gibbs energy for %s at %g K.', phase_name, T);
    end
    G = point.G_atom;
    x_out = carbon_fraction(point);
end

function dGm = nucleation_gap(database, T, x0)
%NUCLEATION_GAP Parallel-tangent gap, ferrite below the austenite tangent.
    [g0, ~] = g_atom(database, 'FCC_A1', x0, T, 1);
    dx = 2e-4;
    [g_plus, ~] = g_atom(database, 'FCC_A1', min(x0 + dx, 0.08), T, 1);
    [g_minus, ~] = g_atom(database, 'FCC_A1', max(x0 - dx, 1e-5), T, 1);
    slope = (g_plus - g_minus) / (min(x0 + dx, 0.08) - max(x0 - dx, 1e-5));
    samples = logspace(-5, log10(max(x0, 1e-4)), 24);
    dGm = 0;
    for x = samples
        ga = g_atom(database, 'BCC_A2', x, T, 3);
        gap = ga - (g0 + slope * (x - x0));
        dGm = min(dGm, gap);
    end
end

function info = tie_pair(database, T, x_carbon, phase_names)
%TIE_PAIR Lower convex hull on a fine constitution grid.
    xs = [];
    Gs = [];
    labels = {};
    for p = 1:numel(phase_names)
        name = phase_names{p};
        if strcmp(name, 'CEMENTITE_D011')
            point = calphad.equilibrium.constitution_energy( ...
                database, name, site_fractions(1), T);
            if point.ok
                xs(end + 1) = carbon_fraction(point); %#ok<AGROW>
                Gs(end + 1) = point.G_atom; %#ok<AGROW>
                labels{end + 1} = name; %#ok<AGROW>
            end
            continue
        end
        if strcmp(name, 'BCC_A2')
            y_values = [0, logspace(-6, -2, 18), linspace(0.012, 0.08, 12)];
        else
            y_values = [0, logspace(-5, -1, 24), linspace(0.11, 0.22, 8)];
        end
        for y = y_values
            y = min(max(y, 0), 0.49);
            point = calphad.equilibrium.constitution_energy( ...
                database, name, site_fractions(y), T);
            if ~point.ok
                continue
            end
            xs(end + 1) = carbon_fraction(point); %#ok<AGROW>
            Gs(end + 1) = point.G_atom; %#ok<AGROW>
            labels{end + 1} = name; %#ok<AGROW>
        end
    end
    hull = calphad.equilibrium.binary_lower_hull(xs, Gs, labels);
    info.x_alpha = nan;
    info.x_gamma = nan;
    info.x_cem = nan;
    info.f_alpha = 0;
    info.f_gamma = 0;
    info.f_cem = 0;
    present = {};
    for k = 1:numel(hull.tie)
        x_left = hull.x(k);
        x_right = hull.x(k + 1);
        if x_carbon + 1e-8 < x_left || x_carbon - 1e-8 > x_right
            continue
        end
        if ~hull.tie(k) && strcmp(hull.label{k}, hull.label{k + 1})
            present = {hull.label{k}};
            if strcmp(hull.label{k}, 'BCC_A2')
                info.f_alpha = 1;
                info.x_alpha = x_carbon;
            elseif strcmp(hull.label{k}, 'FCC_A1')
                info.f_gamma = 1;
                info.x_gamma = x_carbon;
            end
            break
        end
        pair = {hull.label{k}, hull.label{k + 1}};
        present = pair;
        span = x_right - x_left;
        f_right = 0;
        if span > 0
            f_right = (x_carbon - x_left) / span;
        end
        f_left = 1 - f_right;
        info = assign_end(info, hull.label{k}, x_left, f_left);
        info = assign_end(info, hull.label{k + 1}, x_right, f_right);
        break
    end
    if isempty(present)
        info.names = 'none';
    else
        info.names = strjoin(present, '+');
    end
end

function info = assign_end(info, name, x_value, fraction)
    if strcmp(name, 'BCC_A2')
        info.x_alpha = x_value;
        info.f_alpha = fraction;
    elseif strcmp(name, 'FCC_A1')
        info.x_gamma = x_value;
        info.f_gamma = fraction;
    elseif strcmp(name, 'CEMENTITE_D011')
        info.x_cem = x_value;
        info.f_cem = fraction;
    end
end

function y = site_fractions(y_carbon)
    y = {1, [y_carbon; 1 - y_carbon]};
end

function x_star = composition_at_gap(database, T, target)
%COMPOSITION_AT_GAP Carbon fraction where G_bcc - G_fcc equals target.
    xs = [1e-4, logspace(-3, log10(0.09), 28)];
    gaps = nan(size(xs));
    for k = 1:numel(xs)
        gaps(k) = g_atom(database, 'BCC_A2', xs(k), T, 3) - g_atom(database, 'FCC_A1', xs(k), T, 1);
    end
    x_star = nan;
    for k = 1:numel(xs) - 1
        if ~isfinite(gaps(k)) || ~isfinite(gaps(k + 1))
            continue
        end
        if (gaps(k) - target) * (gaps(k + 1) - target) <= 0
            span = gaps(k + 1) - gaps(k);
            if abs(span) < 1e-9
                x_star = xs(k);
            else
                x_star = xs(k) + (target - gaps(k)) / span * (xs(k + 1) - xs(k));
            end
            return
        end
    end
end

function x_acm = cementite_tangent(database, T)
%CEMENTITE_TANGENT Austenite carbon where the cementite point is tangent to FCC.
    point = calphad.equilibrium.constitution_energy(database, 'CEMENTITE_D011', site_fractions(1), T);
    if ~point.ok
        x_acm = nan;
        return
    end
    x_cem = carbon_fraction(point);
    g_cem = point.G_atom;
    y_values = linspace(0.002, 0.20, 40);
    xs = nan(size(y_values));
    Gs = xs;
    for k = 1:numel(y_values)
        fcc = calphad.equilibrium.constitution_energy( ...
            database, 'FCC_A1', site_fractions(y_values(k)), T);
        if fcc.ok
            xs(k) = carbon_fraction(fcc);
            Gs(k) = fcc.G_atom;
        end
    end
    x_acm = nan;
    for k = 1:numel(xs) - 1
        if ~isfinite(xs(k)) || ~isfinite(xs(k + 1))
            continue
        end
        slope = (Gs(k + 1) - Gs(k)) / (xs(k + 1) - xs(k));
        from_cem = (g_cem - Gs(k)) / (x_cem - xs(k));
        from_next = (g_cem - Gs(k + 1)) / (x_cem - xs(k + 1));
        if (from_cem - slope) * (from_next - slope) <= 0
            x_acm = 0.5 * (xs(k) + xs(k + 1));
            return
        end
    end
end

function xc = carbon_fraction(point)
    xc = nan;
    for i = 1:numel(point.elements)
        if strcmpi(point.elements{i}, 'C')
            xc = point.x(i);
        end
    end
end
