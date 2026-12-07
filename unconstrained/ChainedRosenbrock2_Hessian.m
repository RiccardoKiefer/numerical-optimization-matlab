function [Hessfk] = ChainedRosenbrock2_Hessian(x)

n = length(x);

% Preallocate diagonal and off-diagonal values
d = zeros(n, 1);         % Main diagonal
nd = zeros(n - 1, 1);    % Off-diagonal

% Function handles for Hessian elements
Hessf_d = @(x) 1200 * x(1)^2 - 400 * x(2) + 202;  
Hessf_nd = @(x) -400 * x(1);
Hess_nn = 200;

% Compute main diagonal and off-diagonal entries
d(1) = Hessf_d(x) - 200; % First element adjustment
for i = 1:n-1
    nd(i) = Hessf_nd(x); % Off-diagonal entries
    x = circshift(x, -1);
    d(i+1) = Hessf_d(x); % Main diagonal entries
end
d(n) = Hess_nn; % Last diagonal entry

% Construct sparse tridiagonal Hessian
Hessfk = spdiags([[nd; 0], d, [0; nd]], [-1, 0, 1], n, n);

end