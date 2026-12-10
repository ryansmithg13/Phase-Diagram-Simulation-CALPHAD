function plot_fe_c_diffusion()
%PLOT_FE_C_DIFFUSION Carbon profiles for an Fe-C alpha-gamma couple at 1050 K.
%   The bar, temperature, and tie-line are the segregation example. Curves
%   are the initial step, two intermediate times, and the final state.
%   Vertical lines mark the alpha-gamma interface at those times.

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
    times = [0, 200, 400, 800];
    result = calphad.diffusion.fe_c_segregation( ...
        database, 1050, 0.01, 150e-6, 25, 61, 800, times);
    out = fullfile(here, 'examples', 'fe_c_diffusion.png');
    colors = [ ...
        0.85, 0.33, 0.02; ...
        0.00, 0.45, 0.22; ...
        0.48, 0.12, 0.55; ...
        0.05, 0.22, 0.62];
    figure('visible', 'off', 'position', [80, 80, 980, 700]);
    hold on;
    y_top = result.x_gamma * 1.2;
    handles = [];
    labels = {};
    for k = 1:numel(result.frames)
        frame = result.frames(k);
        style = '-';
        if frame.t <= 0
            style = '--';
        end
        color = colors(min(k, size(colors, 1)), :);
        handles(end + 1) = plot(frame.z * 1e6, frame.x, style, ...
            'Color', color, 'LineWidth', 3.6); %#ok<AGROW>
        labels{end + 1} = sprintf('%g s, interface %.1f um', frame.t, frame.s * 1e6); %#ok<AGROW>
        plot([frame.s, frame.s] * 1e6, [0, y_top], ':', ...
            'Color', color, 'LineWidth', 2.8, 'HandleVisibility', 'off');
    end
    hold off;
    xlabel('distance (micrometers)');
    ylabel('carbon atom fraction');
    title('Fe-C at 1050 K: carbon profiles at 0, 200, 400, and 800 s');
    legend(handles, labels, 'Location', 'northeast');
    grid on;
    xlim([0, result.length_m * 1e6]);
    ylim([0, y_top]);
    print(out, '-dpng', '-r140');
    balance = (result.carbon_final - result.carbon_initial) / result.carbon_initial;
    fprintf('Wrote %s\n', out);
    fprintf('Ran %s\n', result.interpreter);
    fprintf('Tie-line x_C ferrite %.6g, austenite %.6g\n', result.x_alpha, result.x_gamma);
    for k = 1:numel(result.frames)
        frame = result.frames(k);
        fprintf('t = %.6g s, interface %.3f um\n', frame.t, frame.s * 1e6);
    end
    fprintf('Carbon inventory change %+0.4g relative\n', balance);
end
