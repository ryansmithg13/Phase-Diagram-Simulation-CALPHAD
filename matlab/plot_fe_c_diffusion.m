function plot_fe_c_diffusion()
%PLOT_FE_C_DIFFUSION Initial and final carbon profiles for an Fe-C alpha-gamma couple.
%   Temperature is inside the assessed bcc-fcc field. The interface
%   compositions are that tie-line. Carbon flux is the mobility times the
%   thermodynamic factor of fe_c_assessed.

    if exist('OCTAVE_VERSION', 'builtin')
        fprintf('Interpreter: GNU Octave %s\n', OCTAVE_VERSION);
        graphics_toolkit('gnuplot');
    else
        fprintf('Interpreter: MATLAB %s\n', version);
    end
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    addpath(fullfile(here, 'examples'));

    database = fe_c_assessed();
    result = calphad.diffusion.fe_c_segregation(database, 1050, 0.01, 150e-6, 25, 61, 800);
    out = fullfile(here, 'examples', 'fe_c_diffusion.png');
    figure('visible', 'off', 'position', [80, 80, 960, 680]);
    z0 = result.z_initial * 1e6;
    z1 = result.z * 1e6;
    y_top = max(result.x_gamma * 1.15, max(result.x_final));
    plot(z0, result.x_initial, '--', 'Color', [0.85, 0.33, 0.02], 'LineWidth', 2.4);
    hold on;
    plot(z1, result.x_final, '-', 'Color', [0.05, 0.25, 0.55], 'LineWidth', 2.2);
    plot([result.s_initial, result.s_initial] * 1e6, [0, y_top], ...
        ':', 'Color', [0.15, 0.15, 0.15], 'LineWidth', 1.3);
    plot([result.s_final, result.s_final] * 1e6, [0, y_top], ...
        '-', 'Color', [0.7, 0.15, 0.1], 'LineWidth', 1.4);
    hold off;
    xlabel('distance (micrometers)');
    ylabel('carbon atom fraction');
    title('Fe-C at 1050 K: initial and final carbon profiles in alpha and gamma');
    legend({'initial carbon', 'final carbon', 'initial alpha-gamma interface', ...
        'final alpha-gamma interface'}, 'Location', 'northeast');
    grid on;
    xlim([0, result.length_m * 1e6]);
    ylim([0, max(result.x_gamma * 1.25, max(result.x_final) * 1.05)]);
    print(out, '-dpng', '-r140');
    balance = (result.carbon_final - result.carbon_initial) / result.carbon_initial;
    fprintf('Wrote %s\n', out);
    fprintf('Ran %s\n', result.interpreter);
    fprintf('Tie-line x_C ferrite %.6g, austenite %.6g\n', result.x_alpha, result.x_gamma);
    fprintf('Interface %.3f um -> %.3f um after %.3g s (%d steps)\n', ...
        result.s_initial * 1e6, result.s_final * 1e6, result.t, result.steps);
    fprintf('Carbon inventory change %+0.4g relative\n', balance);
    fprintf('Max interface Courant number %.3g; largest step / explicit Fourier limit %.3g\n', ...
        result.max_interface_cfl, result.max_explicit_ratio);
    gamma_side = result.x_final(result.phase_edge + 2);
    fprintf('Austenite next to the interface x_C %.6g, alloy was %.6g\n', gamma_side, result.x_alloy);
end
