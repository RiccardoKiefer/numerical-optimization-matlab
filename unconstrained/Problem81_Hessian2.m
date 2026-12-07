function [Hessfk] = Problem81_Hessian2(x)

n = length(x);

% Preallocate diagonal and off-diagonal values
d = zeros(n, 1);         % Main diagonal
nd = zeros(n - 1, 1);    % Off-diagonal

% Function handles for Hessian elements
Hessf_d = @(x) (2 - x(1)^2 - log(x(2)))/x(2)^2 + 6*x(2)^2 + 2*log(x(3)) - 2; 
Hessf_nd = @(x) 2*x(1)/x(2);
Hess_nn = 2 - (x(n-1)^2 - log(x(n)))/x(n)^2;

% Compute main diagonal and off-diagonal entries
d(1) = 12*x(1)^2 + 2*log(x(2)) - 4; % First element
for i = 1:n-1
    d(i+1) = Hessf_d(x); % Main diagonal entries
    nd(i) = Hessf_nd(x); % Off-diagonal entries
    x = circshift(x, -1);
end
d(n) = Hess_nn; % Last diagonal entry

% Construct sparse tridiagonal Hessian
Hessfk = spdiags([[nd; 0], d, [0; nd]], [-1, 0, 1], n, n);

end