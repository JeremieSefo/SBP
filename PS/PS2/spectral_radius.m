x_l = -2; 
x_r =  2;

m_vals = [101, 201, 301, 401, 501];

rho_vals = zeros(length(m_vals),1);
h_vals   = zeros(length(m_vals),1);

for k = 1:length(m_vals)

    m = m_vals(k);
    h = (x_r - x_l)/(m-1);

    SBP4;   % must define D1 here

    lambda = eig(D1);                 % all eigenvalues
    rho    = max(abs(lambda));        % spectral radius

    h_vals(k)   = h;
    rho_vals(k) = rho;

end

% ---- Plot rho vs h ----
hold on;
plot(h_vals, rho_vals, '-o', 'LineWidth', 2);
plot(h_vals, 1./2*h_vals, '-*', 'LineWidth', 2);
legend('\rho(D_1)', '1/h^2');
grid on;
hold off;



