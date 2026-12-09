function check_diffusion()
%CHECK_DIFFUSION Mobility, thermodynamic factor, tracer catalog, and Fe-C segregation.
%   The Fe-C run is the same coupling as plot_fe_c_diffusion, shortened so
%   the balance and the interface motion can be checked without the figure.

    if exist('OCTAVE_VERSION', 'builtin')
        fprintf('Interpreter: GNU Octave %s\n', OCTAVE_VERSION);
    else
        fprintf('Interpreter: MATLAB %s\n', version);
    end
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    addpath(fullfile(here, 'examples'));

    database = fe_c_assessed();
    check_ideal_factor(database);
    check_austenite_factor(database);
    check_potential_flux_identity(database);
    check_catalog();
    check_segregation(database);
    fprintf('diffusion checks passed\n');
end

function check_ideal_factor(database)
    T = 1200;
    y = 1e-4;
    factor = calphad.diffusion.thermodynamic_factor(database, 'FCC_A1', y, T);
    R = calphad.data_model.R;
    check_close('dilute fcc factor', factor, R * T, 0.03 * R * T);
    D = calphad.diffusion.chemical_diffusivity(database, 'FCC_A1', y, T);
    M = calphad.diffusion.carbon_mobility('FCC_A1', y, T);
    check_close('D is M times the factor', D, M * factor, 1e-18);
    require(D > 0, 'dilute austenite diffusivity is positive');
end

function check_austenite_factor(database)
    T = 1200;
    y = 0.05;
    factor = calphad.diffusion.thermodynamic_factor(database, 'FCC_A1', y, T);
    R = calphad.data_model.R;
    L = -34671;
    expected = R * T - 2 * L * y * (1 - y);
    check_close('fcc interaction factor', factor, expected, 0.02 * expected);
    ferrite = calphad.diffusion.chemical_diffusivity(database, 'BCC_A2', 1e-4, 1050);
    austenite = calphad.diffusion.chemical_diffusivity(database, 'FCC_A1', 1e-4, 1050);
    require(ferrite > 20 * austenite, 'ferrite carbon diffuses faster than austenite at 1050 K');
    fprintf('D_C ferrite %.3e m^2/s, austenite %.3e m^2/s at 1050 K, y=1e-4\n', ferrite, austenite);
end

function check_potential_flux_identity(database)
    phase = 'FCC_A1';
    T = 1200;
    y = 0.02;
    a = 1;
    M = calphad.diffusion.carbon_mobility(phase, y, T);
    [factor, ~, dmu_dy] = calphad.diffusion.thermodynamic_factor(database, phase, y, T);
    du = 1e-4;
    dz = 1e-6;
    dmu_dz = dmu_dy * (du / a) / dz;
    J = calphad.diffusion.potential_flux(phase, y, M, dmu_dz, a);
    D = M * factor;
    J_fick = -D * du / dz;
    check_close('potential flux matches Fick', J, J_fick, 1e-6 * max(1, abs(J_fick)));
end

function check_catalog()
    catalog = calphad.diffusion.diffusivity_catalog();
    required = {'C', 'FE', 'AG', 'CU', 'AU', 'CR', 'NI', 'MO'};
    for k = 1:numel(required)
        found = false;
        for row = 1:numel(catalog)
            if strcmp(catalog(row).element, required{k})
                require(~isempty(catalog(row).source), [required{k}, ' has a citation']);
                found = true;
            end
        end
        require(found, [required{k}, ' is in the diffusivity catalog']);
    end
    T = 1200;
    k_B = 8.617333262145e-5;
    D_cu = calphad.diffusion.tracer_diffusivity('CU', 'FCC_A1', T);
    expected = 0.200e-4 * exp(-2.05 / (k_B * T));
    check_close('Raabe copper tracer', D_cu, expected, 1e-18);
    D_neu = calphad.diffusion.neumann_tracer('CU', T);
    neu = 0.13e-4 * exp(-2.05 / (k_B * T)) + 4.5e-4 * exp(-2.46 / (k_B * T));
    check_close('Neumann copper tracer', D_neu, neu, 1e-18);
    require(isnan(calphad.diffusion.tracer_diffusivity('FE', 'FCC_A1', T)), ...
        'fcc iron is absent from the Raabe table');
    M = calphad.diffusion.tracer_mobility(D_cu, T);
    check_close('Einstein mobility', M * calphad.data_model.R * T, D_cu, 1e-20);
    missing = calphad.diffusion.sources_not_read();
    require(numel(missing) >= 5, 'unread sources are listed');
    fprintf('Unread diffusivity sources: %d\n', numel(missing));
end

function check_segregation(database)
    result = calphad.diffusion.fe_c_segregation(database, 1050, 0.01, 150e-6, 21, 41, 200);
    require(result.s_final > result.s_initial, 'ferrite grows into austenite');
    require(result.max_interface_cfl <= 0.25, 'interface advance stays inside a quarter of a spacing');
    balance = abs(result.carbon_final - result.carbon_initial) / result.carbon_initial;
    require(balance < 0.02, 'carbon inventory changes by less than 2 percent');
    x_final_gamma = result.x_final(result.phase_edge + 1);
    check_close('interface austenite', x_final_gamma, result.x_gamma, 1e-6);
    x_final_alpha = result.x_final(result.phase_edge);
    check_close('interface ferrite', x_final_alpha, result.x_alpha, 1e-6);
    neighbor = result.x_final(result.phase_edge + 2);
    require(neighbor > result.x_alloy, 'austenite beside the interface is enriched above the alloy');
    require(neighbor < result.x_gamma + 1e-4, 'enriched austenite stays at or below the tie-line');
    fprintf(['Fe-C %.0f K: interface %.2f um -> %.2f um, carbon balance %.3g, ' ...
        'austenite neighbor x_C %.5f (alloy %.5f, tie-line %.5f)\n'], ...
        result.T, result.s_initial * 1e6, result.s_final * 1e6, balance, ...
        neighbor, result.x_alloy, result.x_gamma);
    fprintf('Ran %s\n', result.interpreter);
end

function check_close(label, actual, expected, tolerance)
    if abs(actual - expected) > tolerance
        error('check:diffusion', '%s: got %.8g, expected %.8g, tolerance %.3g.', ...
            label, actual, expected, tolerance);
    end
end

function require(condition, label)
    if ~condition
        error('check:diffusion', '%s.', label);
    end
end
