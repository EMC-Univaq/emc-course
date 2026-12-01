function do_pdfcdf_compare(ax_pdf, ax_cdf, data_MC, data_PCE, tag)
%DO_PDFCDF_COMPARE  Compare the PDF and CDF of the Monte Carlo samples DATA_MC
%   and of the PCE samples DATA_PCE (kernel estimates) in the axes AX_PDF and
%   AX_CDF. TAG is a frequency in Hz (preferred) or a ready-made string.
%
%   Requires: freq_label.m

    if isnumeric(tag)
        tag = freq_label(tag);
    end

    % --- PDF ---
    [fMC,xMC]   = ksdensity(data_MC);
    [fPCE,xPCE] = ksdensity(data_PCE);
    plot(ax_pdf, xMC, fMC, 'k--','LineWidth',1.3); hold(ax_pdf,'on');
    plot(ax_pdf, xPCE, fPCE, 'b-' ,'LineWidth',1.3);
    grid(ax_pdf,'on'); box(ax_pdf,'on');
    xlabel(ax_pdf, '$|Z_R|$ [$\Omega$]', 'Interpreter','latex');
    ylabel(ax_pdf, '$\mathrm{PDF}$', 'Interpreter','latex');
    title(ax_pdf, sprintf('PDF at %s', tag), 'Interpreter','latex');
    legend(ax_pdf, {'$\mathrm{MC}$','$\mathrm{PCE}$'}, 'Location','best','Interpreter','latex');
    set(ax_pdf,'TickLabelInterpreter','latex');

    % --- CDF ---
    [FMC,xMC]   = ksdensity(data_MC,  'Function','cdf');
    [FPCE,xPCE] = ksdensity(data_PCE, 'Function','cdf');
    plot(ax_cdf, xMC, FMC, 'k--','LineWidth',1.3); hold(ax_cdf,'on');
    plot(ax_cdf, xPCE, FPCE, 'b-' ,'LineWidth',1.3);
    grid(ax_cdf,'on'); box(ax_cdf,'on');
    xlabel(ax_cdf, '$|Z_R|$ [$\Omega$]', 'Interpreter','latex');
    ylabel(ax_cdf, '$\mathrm{CDF}$', 'Interpreter','latex');
    title(ax_cdf, sprintf('CDF at %s', tag), 'Interpreter','latex');
    legend(ax_cdf, {'$\mathrm{MC}$','$\mathrm{PCE}$'}, 'Location','best','Interpreter','latex');
    set(ax_cdf,'TickLabelInterpreter','latex');
end
