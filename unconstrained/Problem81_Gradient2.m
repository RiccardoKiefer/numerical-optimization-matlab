function [gradfk] = Problem81_Gradient2(x)

n = length(x);
gradfk = zeros(n,1);

for i = 1:n
    if i == 1
        % First element
        gradfk(i) = 2*x(i)*(2*x(i)^2 + log(i+1) - 2*x(i));
    elseif i == n
        % Last element
        gradfk(i) = (x(i-1)^2 + log(x(i)) - 1)/x(i);
    else
        % Middle elements
        gradfk(i) = (x(i-1)^2 + log(x(i)) - 1)/x(i) + 2*(x(i)^3 + log(x(i+1)) - x(i));
    end
end

end
