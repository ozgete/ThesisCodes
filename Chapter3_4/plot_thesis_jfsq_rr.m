function plot_thesis_jfsq_rr(datafile, output_dir)
%PLOT_THESIS_JFSQ_RR Recreate the Chapter 4 JFSQ--RR comparison figures.
%
% Uses SAVED Monte Carlo results only. It DOES NOT run the DES simulation.
%
% Usage (from the folder containing the .mat file):
%   plot_thesis_jfsq_rr
%   plot_thesis_jfsq_rr('jsq_des_crn_iid_screened_results.mat')
%
% Outputs (PNG and PDF):
%   exact_JFSQ_minus_RR_top       (X1, X2, X3; as in Chapter 4)
%   exact_JFSQ_minus_RR_bottom    (Xplus1, Xplus2; as in Chapter 4)
%   exact_JFSQ_minus_RR_all       (all five panels on one figure)
%
% Key distinction from the original simulation's plotting function:
%   x_j = mean_r Beff(j,r) = beta_j + mean_r sqrt(n)*(mean(mu_r)-1).
% The horizontal coordinate is the REPLICATION-AVERAGED realised effective
% slack, NOT the nominal beta. See the thesis/README for this distinction.
%
% The vertical coordinates and uncertainty bars are exactly the SAVED
% paired Monte Carlo summaries mJR and ciJR. No results are recalculated.
%
% NOTE: A negative X1 difference means more idle servers under JFSQ,
% whereas negative X2 / Xplus2 differences mean less congestion.

    if nargin < 1 || isempty(datafile)
        datafile = 'jsq_des_crn_iid_screened_results.mat';
        if ~isfile(datafile) && isfile('jsq_des_crn_iid_screened_results(1).mat')
            datafile = 'jsq_des_crn_iid_screened_results(1).mat';
        end
    end
    if nargin < 2 || isempty(output_dir)
        output_dir = 'figures_from_saved_mat';
    end
    if ~isfile(datafile)
        error('Cannot find the MAT file: %s', datafile);
    end
    if ~isfolder(output_dir)
        mkdir(output_dir);
    end

    S = load(datafile, 'Beff', 'mJR', 'ciJR', 'beta_values');
    for k = {'Beff','mJR','ciJR','beta_values'}
        if ~isfield(S, k{1})
            error('The MAT file is missing required variable: %s', k{1});
        end
    end

    % Rows are beta settings; columns of mJR/ciJR are [X1 X2 X3 Xplus1 Xplus2].
    x = mean(S.Beff, 2);
    M = S.mJR;
    CI = S.ciJR;
    nB = numel(S.beta_values);
    if numel(x) ~= nB || ~isequal(size(M), [nB, 5]) || ~isequal(size(CI), [nB, 5])
        error('Inconsistent dimensions: expected Beff [nBeta x R] and mJR/ciJR [nBeta x 5].');
    end
    if any(~isfinite(x)) || any(~isfinite(M(:))) || any(~isfinite(CI(:))) || any(CI(:) < 0)
        error('Input data contain invalid values.');
    end

    % Ensure left-to-right increasing effective slack, even if input rows change.
    [x, ix] = sort(x(:));
    M = M(ix,:);
    CI = CI(ix,:);

    % The thesis shorthand is varsigma+nu; the code uses the sample mean
    % of varsigma^n+nu^n over the R replications at each nominal beta.
    x_label = '$\varsigma+\nu$';
    names = {'$X_1$', '$X_2$', '$X_3$', '$X_{+1}$', '$X_{+2}$'};
    line_colour = [0.8500 0.3250 0.0980];

    x_limits = [0, 3.1];
    y_limits = [ ...
        -1.05, 0.05; ... % X1
        -1.40, 0.05; ... % X2
        -0.30, 0.03; ... % X3
        -1.60, 0.05; ... % Xplus1
        -1.55, 0.05];    % Xplus2
    y_ticks = { ...
        -1.0:0.2:0, ...
        [-1.0 -0.5 0], ...
        -0.30:0.05:0, ...
        [-1.5 -1.0 -0.5 0], ...
        [-1.5 -1.0 -0.5 0]};

    % Figure as split: first three quantities.
    fig_top = figure('Color','w', 'Position',[100 100 1600 468]);
    for j = 1:3
        subplot(1,3,j);
        draw_panel(x, M(:,j), CI(:,j), names{j}, x_label, ...
            line_colour, x_limits, y_limits(j,:), y_ticks{j});
    end
    save_figures(fig_top, output_dir, 'exact_JFSQ_minus_RR_top');

    % Figure as split: remaining two quantities.
    fig_bottom = figure('Color','w', 'Position',[120 120 1200 520]);
    for j = 4:5
        subplot(1,2,j-3);
        draw_panel(x, M(:,j), CI(:,j), names{j}, x_label, ...
            line_colour, x_limits, y_limits(j,:), y_ticks{j});
    end
    save_figures(fig_bottom, output_dir, 'exact_JFSQ_minus_RR_bottom');

    % Optional convenient single-page version containing all five panels.
    fig_all = figure('Color','w', 'Position',[140 140 1600 920]);
    for j = 1:5
        subplot(2,3,j);
        draw_panel(x, M(:,j), CI(:,j), names{j}, x_label, ...
            line_colour, x_limits, y_limits(j,:), y_ticks{j});
    end
    save_figures(fig_all, output_dir, 'exact_JFSQ_minus_RR_all');

    fprintf('\nFigures reproduced from saved results (no DES run).\n');
    fprintf('Source: %s\n', datafile);
    fprintf('Output directory: %s\n', output_dir);
    fprintf('Horizontal x = mean(Beff, 2) across replications.\n');
    fprintf('Vertical data = mJR with error-bar half-width ciJR.\n\n');
    disp(table(S.beta_values(:), mean(S.Beff,2), ...
        'VariableNames', {'NominalBeta', 'MeanRealisedEffectiveSlack'}));
end

function draw_panel(x, y, halfwidth, panel_name, x_label, ...
                    line_colour, x_limits, y_limits, y_ticks)
    ax = gca;
    hold(ax, 'on');
    grid(ax, 'on');
    box(ax, 'on');

    xlim(ax, x_limits);
    ylim(ax, y_limits);
    xticks(ax, [0 1 2 3]);
    yticks(ax, y_ticks);

    % Horizontal zero reference, behind the observations and error bars.
    plot(ax, x_limits, [0 0], '--', ...
        'Color', [0.33 0.33 0.33], 'LineWidth', 1.0, ...
        'HandleVisibility', 'off');

    % Unmodified paired Monte Carlo means and 95% CI half-widths.
    errorbar(ax, x, y, halfwidth, '-o', ...
        'LineWidth',1.8, 'MarkerSize',7, 'CapSize',5, ...
        'Color',line_colour, 'MarkerFaceColor','none');

    xlabel(ax, x_label, 'Interpreter','latex', 'FontSize',21);
    ylabel(ax, 'mean paired difference', ...
        'Interpreter','latex', 'FontSize',19);
    title(ax, panel_name, 'Interpreter','latex', 'FontSize',24);
    set(ax, 'FontSize',16, 'LineWidth',0.7, ...
        'TickLabelInterpreter','latex', 'Layer','top');

    % Re-assert the fixed limits after plotting (no autoscaling).
    xlim(ax, x_limits);
    ylim(ax, y_limits);
end

function save_figures(fig, output_dir, basename)
    pngfile = fullfile(output_dir, [basename '.png']);
    pdffile = fullfile(output_dir, [basename '.pdf']);
    % exportgraphics preserves clean vector graphics in the PDF.
    exportgraphics(fig, pngfile, 'Resolution',300);
    exportgraphics(fig, pdffile, 'ContentType','vector');
    fprintf('Saved %s (.png and .pdf)\n', fullfile(output_dir, basename));
end
