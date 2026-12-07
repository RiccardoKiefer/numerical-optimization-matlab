function [Hessfk] = Problem81_Hessian3(x)

n = length(x);

% Preallocate diagonal and off-diagonal values
d = zeros(n, 1);         % Main diagonal
nd = zeros(n - 1, 1);    % Off-diagonal

% Function handles for Hessian elements
Hessf_d = @(x1, x2, x3) (2 - x1^2 - log(x2))/x2^2 + 6*x2^2 + 2*log(x3) - 2; 
Hessf_nd = @(x1, x2) 2*x1/x2;
Hess_nn = 2 - (x(n-1)^2 - log(x(n)))/x(n)^2;


% Compute main diagonal and off-diagonal entries in parallel
for i = 1:n
    if i == 1
        % First diagonal element
        d(i) = 12*x(i)^2 + 2*log(x(i+1)) - 4;
        nd(i) = Hessf_nd(x(i), x(i+1)); 
    elseif i == n
        % Last diagonal element
        d(i) = Hess_nn;
    else
        % Intermediate diagonal elements
        d(i) = Hessf_d(x(i-1), x(i), x(i+1));
        nd(i) = Hessf_nd(x(i), x(i+1)); % Off-diagonal (below or above main)
    end
end

% Construct the sparse Hessian matrix
Hessfk = spdiags([[nd; 0], d, [0; nd]], [-1, 0, 1], n, n);

end