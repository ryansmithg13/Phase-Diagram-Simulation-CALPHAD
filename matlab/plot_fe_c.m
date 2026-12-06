function plot_fe_c()
%PLOT_FE_C Temperature versus carbon atom fraction from the Fe-C hull.
%   Every marker is an end of a tie-line returned by map_binary. Lines join
%   those calculated points at neighboring temperatures. No composition is
%   inserted by hand. Fe-Cr-Ni is not drawn: the interaction example has
%   no Cr, Fe, or Ni unary lattice stabilities, and the Fe-Ni parameters
%   are unpublished.

    if exist('OCTAVE_VERSION', 'builtin')
        fprintf('Interpreter: GNU Octave %s\n', OCTAVE_VERSION);
        graphics_toolkit('gnuplot');
    else
        fprintf('Interpreter: MATLAB %s\n', version);
    end

    database = fe_c_assessed();
    phases = {'LIQUID', 'BCC_A2', 'FCC_A1', 'CEMENTITE_D011', 'GRAPHITE', 'HCP_A3'};
    temperatures = 1000:25:1800;
    diagram = calphad.equilibrium.map_binary(database, 'C', temperatures, phases, ...
        calphad.data_model.solver_options('grid_n', 41));
    if isempty(diagram.ties)
        error('plot:fe_c', 'The Fe-C hull returned no tie-lines, so no boundary was drawn.');
    end

    figure('visible', 'off');
    hold on;
    pairs = pair_keys(diagram.ties);
    colors = lines(max(numel(pairs), 1));
    for p = 1:numel(pairs)
        rows = [];
        for k = 1:numel(diagram.ties)
            key = [diagram.ties(k).phase_left, '/', diagram.ties(k).phase_right];
            if strcmp(key, pairs{p})
                rows(end + 1) = k; %#ok<AGROW>
            end
        end
        [~, order] = sort([diagram.ties(rows).T]);
        rows = rows(order);
        draw_boundary(diagram.ties, rows, 'x_left', colors(p, :));
        draw_boundary(diagram.ties, rows, 'x_right', colors(p, :));
        for k = rows
            plot([diagram.ties(k).x_left, diagram.ties(k).x_right], ...
                [diagram.ties(k).T, diagram.ties(k).T], ...
                'Color', [0.75, 0.75, 0.75]);
        end
    end
    plotted = false(1, numel(diagram.ties));
    for p = 1:numel(pairs)
        for k = 1:numel(diagram.ties)
            key = [diagram.ties(k).phase_left, '/', diagram.ties(k).phase_right];
            if strcmp(key, pairs{p}) && ~plotted(k)
                plot(diagram.ties(k).x_left, diagram.ties(k).T, 'o', ...
                    'Color', colors(p, :), 'MarkerSize', 3);
                plot(diagram.ties(k).x_right, diagram.ties(k).T, 'o', ...
                    'Color', colors(p, :), 'MarkerSize', 3);
                plotted(k) = true;
            end
        end
    end
    xlabel('carbon atom fraction');
    ylabel('temperature (K)');
    title('Fe-C phase boundaries from the lower convex hull');
    legend(pairs, 'Location', 'northeast');
    xlim([0, 1]);
    ylim([temperatures(1), temperatures(end)]);
    grid on;
    hold off;

    out = fullfile(fileparts(mfilename('fullpath')), 'examples', 'fe_c_diagram.png');
    print(out, '-dpng', '-r120');
    fprintf('Wrote %s from %d tie-lines.\n', out, numel(diagram.ties));
    fprintf('Fe-Cr-Ni was not plotted. The example has no unary lattice stabilities for Cr, Fe, and Ni, and the Fe-Ni interaction is unpublished.\n');
end

function keys = pair_keys(ties)
    keys = {};
    for k = 1:numel(ties)
        key = [ties(k).phase_left, '/', ties(k).phase_right];
        if ~any(strcmp(keys, key))
            keys{end + 1} = key; %#ok<AGROW>
        end
    end
end

function draw_boundary(ties, rows, field_name, color)
    x = [];
    y = [];
    for n = 1:numel(rows)
        if n > 1 && ties(rows(n)).T - ties(rows(n - 1)).T > 40
            if numel(x) >= 2
                plot(x, y, '-', 'Color', color, 'LineWidth', 1.2);
            end
            x = [];
            y = [];
        end
        x(end + 1) = ties(rows(n)).(field_name); %#ok<AGROW>
        y(end + 1) = ties(rows(n)).T; %#ok<AGROW>
    end
    if numel(x) >= 2
        plot(x, y, '-', 'Color', color, 'LineWidth', 1.2);
    end
end
