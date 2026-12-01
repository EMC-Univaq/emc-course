function plot_pdf_cdf(ax_pdf, ax_cdf, data, tag)
%PLOT_PDF_CDF  Normalized histogram with kernel PDF estimate, and empirical CDF,
%   of the Monte Carlo samples DATA in the two axes AX_PDF and AX_CDF.
%   TAG is a frequency in Hz (preferred) or a ready-made string for the title.
%
%   Requires: freq_label.m

    if isnumeric(tag)
        tag = freq_label(tag);
    end

    % --- PDF: normalized histogram + kernel estimate ---
    histogram(ax_pdf, data, 'Normalization','pdf', ...
              'DisplayName','$\mathrm{histogram}$');
    hold(ax_pdf,'on');
    [f_pdf, x_pdf] = ksdensity(data);
    plot(ax_pdf, x_pdf, f_pdf, 'LineWidth',1.6, ...
         'DisplayName','$\mathrm{ksdensity}$');
    grid(ax_pdf,'on'); box(ax_pdf,'on');
    xlabel(ax_pdf, '$|Z_R|$ [$\Omega$]', 'Interpreter','latex');
    ylabel(ax_pdf, '$\mathrm{PDF}$', 'Interpreter','latex');
    title(ax_pdf, sprintf('PDF at %s', tag), 'Interpreter','latex');
    legend(ax_pdf, 'Location','best', 'Interpreter','latex', 'AutoUpdate','off');
    set(ax_pdf, 'TickLabelInterpreter','latex');

    % --- Empirical CDF ---
    data_s = sort(data(:));
    Nn = numel(data_s);
    stairs(ax_cdf, data_s, (1:Nn)/Nn, 'LineWidth',1.2);
    grid(ax_cdf,'on'); box(ax_cdf,'on');
    xlabel(ax_cdf, '$|Z_R|$ [$\Omega$]', 'Interpreter','latex');
    ylabel(ax_cdf, '$\mathrm{CDF}$', 'Interpreter','latex');
    title(ax_cdf, sprintf('CDF at %s', tag), 'Interpreter','latex');
    set(ax_cdf, 'TickLabelInterpreter','latex');
end

