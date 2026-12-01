function Phi = hermite_basis_norm(xi, p)
%HERMITE_BASIS_NORM  Matrix of the orthonormal bases phi_n (n = 0..p) for Xi ~ N(0,1):
%   phi_0 = 1; phi_1 = xi; phi_2 = (xi.^2-1)/sqrt(2!); ...
%   (normalized probabilists' Hermite polynomials, He_n/sqrt(n!)).
%   XI is a vector of samples, PHI is [numel(xi) x (p+1)].
    xi = xi(:);
    N  = numel(xi);
    Phi = zeros(N, p+1);
    Phi(:,1) = 1;                  % n = 0
    if p==0, return; end
    Phi(:,2) = xi;                 % n = 1
    for n = 2:p
        % recurrence of the probabilists' polynomials: He_n = xi.*He_{n-1} - (n-1)*He_{n-2}
        % normalization: phi_n = He_n / sqrt(n!)
        % Phi(:,n) holds phi_{n-1} and Phi(:,n-1) holds phi_{n-2}: rebuild
        % He_{n-1} and He_{n-2} by multiplying by sqrt(factorial(.))
        He_nm1 = Phi(:,n)   * sqrt(factorial(n-1));
        He_nm2 = Phi(:,n-1) * sqrt(factorial(n-2));
        He_n   = xi.*He_nm1 - (n-1)*He_nm2;
        Phi(:,n+1) = He_n / sqrt(factorial(n));
    end
end
