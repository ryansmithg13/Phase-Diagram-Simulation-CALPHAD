function export_stk_driving_force()
%EXPORT_STK_DRIVING_FORCE Composition grid of Fe-C driving forces.
%   G_bcc - G_fcc is the molar energy driving force already used as
%   dG_diffusionless in export_stk_thermo. mu_fcc and mu_bcc are the
%   carbon chemical potentials returned by
%   calphad.diffusion.thermodynamic_factor, which calls carbon_potential.
%   That is the mu whose gradient enters the DICTRA flux. No kinetic
%   constants are introduced here.

    if exist('OCTAVE_VERSION', 'builtin')
        fprintf('Interpreter: GNU Octave %s\n', OCTAVE_VERSION);
    else
        fprintf('Interpreter: MATLAB %s\n', version);
    end
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    addpath(fullfile(here, 'examples'));
    database = fe_c_assessed();
    temperatures = 300:50:1200;
    x_values = [1e-4, 3e-4, 1e-3, 2e-3, 4e-3, 8e-3, 0.012, ...
        0.018330366, 0.03, 0.034660583, 0.049170451, 0.05, 0.08, 0.12, 0.15, 0.16];
    out = fullfile(here, 'examples', 'stk_driving_force_fe04c.csv');
    fid = fopen(out, 'w');
    fprintf(fid, 'T_K,x_C,G_fcc,G_bcc,dG_J_mol,mu_fcc,mu_bcc\n');
    for T = temperatures
        for x = x_values
            [g_fcc, ~, y_fcc] = g_atom(database, 'FCC_A1', x, T, 1);
            [g_bcc, ~, y_bcc] = g_atom(database, 'BCC_A2', x, T, 3);
            [~, mu_fcc] = calphad.diffusion.thermodynamic_factor(database, 'FCC_A1', y_fcc, T);
            [~, mu_bcc] = calphad.diffusion.thermodynamic_factor(database, 'BCC_A2', y_bcc, T);
            fprintf(fid, '%.2f,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n', ...
                T, x, g_fcc, g_bcc, g_bcc - g_fcc, mu_fcc, mu_bcc);
        end
        fprintf('T=%g K  dG(x=0.01833)=%+.2f J/mol\n', T, ...
            g_at_alloy(database, T));
    end
    fclose(fid);
    fprintf('Wrote %s\n', out);
end

function dG = g_at_alloy(database, T)
    x = 0.018330366;
    g_fcc = g_atom(database, 'FCC_A1', x, T, 1);
    g_bcc = g_atom(database, 'BCC_A2', x, T, 3);
    dG = g_bcc - g_fcc;
end

function [G, x_out, y] = g_atom(database, phase_name, x_carbon, T, site_ratio)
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

function y = site_fractions(y_carbon)
    y = {1, [y_carbon; 1 - y_carbon]};
end

function xc = carbon_fraction(point)
    xc = nan;
    for i = 1:numel(point.elements)
        if strcmpi(point.elements{i}, 'C')
            xc = point.x(i);
        end
    end
end
