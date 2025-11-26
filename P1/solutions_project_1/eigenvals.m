function eigenvals(M)
% PLOT_EIGS  Plot eigenvalues of a matrix M in the complex plane
%            with axes scaled tightly around the eigenvalues.
%
% Usage:
%      plot_eigs(M)

    ee = eig(full(M));    % eigenvalues

    re = real(ee);
    im = imag(ee);

    % Determine axis limits with 10% margin
    margin = 0.10;

    re_min = min(re); 
    re_max = max(re);
    im_min = min(im); 
    im_max = max(im);

    re_range = re_max - re_min;
    im_range = im_max - im_min;

    re_min = re_min - margin * re_range;
    re_max = re_max + margin * re_range;

    im_min = im_min - margin * im_range;
    im_max = im_max + margin * im_range;

    % Plot
    figure;
    plot(re, im, 'o', 'MarkerSize', 6); 
    grid on;
    xlabel('Real Part', 'FontSize', 14);
    ylabel('Imaginary Part', 'FontSize', 14);
    title('Eigenvalues of M', 'FontSize', 16);

    axis([re_min re_max im_min im_max]);

    % Report important values
    fprintf('Max real part:  %g\n', max(real(ee)));
    fprintf('Min real part:  %g\n', min(real(ee)));
    fprintf('Max imag part:  %g\n', max(imag(ee)));
    fprintf('Min imag part:  %g\n', min(imag(ee)));
end
