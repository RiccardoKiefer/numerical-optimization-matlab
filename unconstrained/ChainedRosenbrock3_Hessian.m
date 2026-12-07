function [Hessfk] = ChainedRosenbrock3_Hessian(x)

n = length(x);

% Preallocate diagonal and off-diagonal elements
d = zeros(n, 1);       % Main diagonal
nd = zeros(n-1, 1);    % Off-diagonal (sub/super-diagonal)

% Function handles for the Hessian elements
Hessf_d = @(x1, x2) 1200 * x1^2 - 400 * x2 + 202;
Hessf_nd = @(x1) -400 * x1;
Hess_nn = 200;

% Compute main diagonal and off-diagonal entries in parallel
for i = 1:n
    if i == 1
        % First diagonal element
        d(i) = Hessf_d(x(i), x(i+1)) - 200;
        nd(i) = Hessf_nd(x(i));
    elseif i == n
        % Last diagonal element
        d(i) = Hess_nn;
    else
        % Intermediate diagonal elements
        d(i) = Hessf_d(x(i), x(i+1));
        nd(i) = Hessf_nd(x(i)); % Off-diagonal (below or above main)
    end
end

% Construct the sparse Hessian matrix
Hessfk = spdiags([[nd; 0], d, [0; nd]], [-1, 0, 1], n, n);

end