function [gradfk] = ChainedRosenbrock2_Gradient(x)

n = length(x);
gradfk = zeros(n, 1); % Preallocate gradient vector

% Compute gradient in parallel
for i = 1:n
    if i == 1
        % First element
        gradfk(i) = 2 * x(i) - 400 * x(i) * (x(i+1) - x(i)^2) - 2;
    elseif i == n
        % Last element
        gradfk(i) = -200 * (x(i-1)^2 - x(i));
    else
        % Middle elements
        gradfk(i) = -200 * x(i-1)^2 + 202 * x(i) - 400 * x(i) * (x(i+1) - x(i)^2) - 2;
    end
end

end