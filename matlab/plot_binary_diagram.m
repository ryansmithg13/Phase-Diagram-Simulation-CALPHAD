function plot_binary_diagram(diagram, invariants, element_1, element_2, x_label, out_path)
%PLOT_BINARY_DIAGRAM Lines through calculated tie-line ends, with closed markers.
%   The title is "El1-El2 Phase Diagram". Invariant isotherms are horizontal
%   lines at the temperatures returned by binary_invariants.

    figure('visible', 'off', 'position', [80, 80, 960, 680]);
    hold on;
    pairs = pair_keys(diagram.ties);
    colors = lines(max(numel(pairs), 1));
    legend_handles = [];
    legend_labels = {};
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
        color = colors(p, :);
        side_handles = [ ...
            draw_side(diagram.ties, rows, 'x_left', color), ...
            draw_side(diagram.ties, rows, 'x_right', color)];
        used = false;
        for h = side_handles
            if h == 0
                continue
            end
            if ~used
                legend_handles(end + 1) = h; %#ok<AGROW>
                legend_labels{end + 1} = pairs{p}; %#ok<AGROW>
                used = true;
            else
                set(h, 'handlevisibility', 'off');
            end
        end
    end
    for k = 1:numel(invariants)
        legend_handles(end + 1) = plot(invariants(k).x([1, 3]), [invariants(k).T, invariants(k).T], '-', ... %#ok<AGROW>
            'Color', 'k', 'LineWidth', 1.6);
        legend_labels{end + 1} = sprintf('%s (%.1f K)', invariants(k).name, invariants(k).T); %#ok<AGROW>
        plot(invariants(k).x, invariants(k).T * ones(1, 3), 'o', ...
            'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 5, ...
            'HandleVisibility', 'off');
    end
    xlabel(x_label);
    ylabel('temperature (K)');
    title(sprintf('%s-%s Phase Diagram', element_1, element_2));
    if ~isempty(legend_handles)
        legend(legend_handles, legend_labels, 'Location', 'northeast');
    end
    if ~isempty(diagram.T)
        ylim([min(diagram.T), max(diagram.T)]);
    end
    xlim([0, 1]);
    grid on;
    hold off;
    print(out_path, '-dpng', '-r120');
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

function handles = draw_side(ties, rows, field_name, color)
    handles = [];
    x = [];
    y = [];
    step = temperature_step(ties, rows);
    for n = 1:numel(rows)
        if n > 1 && ties(rows(n)).T - ties(rows(n - 1)).T > step
            handles(end + 1) = paint(x, y, color); %#ok<AGROW>
            x = [];
            y = [];
        end
        x(end + 1) = ties(rows(n)).(field_name); %#ok<AGROW>
        y(end + 1) = ties(rows(n)).T; %#ok<AGROW>
    end
    handles(end + 1) = paint(x, y, color); %#ok<AGROW>
    handles = handles(handles ~= 0);
end

function step = temperature_step(ties, rows)
    gaps = [];
    for n = 2:numel(rows)
        gaps(end + 1) = ties(rows(n)).T - ties(rows(n - 1)).T; %#ok<AGROW>
    end
    gaps = gaps(gaps > 0);
    if isempty(gaps)
        step = inf;
    else
        step = 1.5 * min(gaps);
    end
end

function h = paint(x, y, color)
    h = 0;
    if isempty(x)
        return
    end
    if numel(x) >= 2
        h = plot(x, y, '-', 'Color', color, 'LineWidth', 1.3);
    end
    plot(x, y, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 4, ...
        'HandleVisibility', 'off');
end
