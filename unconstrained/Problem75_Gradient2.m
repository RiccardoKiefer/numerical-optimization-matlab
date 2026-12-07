function [gradfk] = Problem75_Gradient2(x)

n = length(x);
gradfk = zeros(n,1);

for i = 1:n
    if i == 1
        % First element
        gradfk(i) = x(i) - 1 - 200*(x(i+1) - x(i))^3;
    elseif i == n
        % Last element
        gradfk(i) = 800*(x(i) - x(i-1))^3;
    else
        % Middle elements
        gradfk(i) = 200*(x(i) - x(i-1))^3 - 800*(x(i+1) - x(i))^3;
    end
end

end
