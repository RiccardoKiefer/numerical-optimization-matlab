function [fk] = ChainedRosenbrock2(x)

n = length(x);
M = 100;

% Function handle for the Rosenbrock function
f = @(x1, x2) (x1 - 1)^2 + M * (x2 - x1^2)^2;

% Preallocate partial sums
partial_sum = zeros(1, n-1);

% Compute partial sums in parallel
parfor i = 1:n-1
    partial_sum(i) = f(x(i), x(i+1));
end

% Combine partial sums
fk = sum(partial_sum);

end