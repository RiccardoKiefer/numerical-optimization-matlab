function [gradfk] = Problem75_Gradient(x)

n = length(x);
gradfk = zeros(n,1);

gradfk(1) = x(1) - 1 - 200*(x(2) - x(1))^3;
gradfk(n) = 800*(x(n) - x(n-1))^3;

gradf = @(x) 200*(x(2) - x(1))^3 - 800*(x(3) - x(2))^3;

for i = 2:n-1

    gradfk(i) = gradf(x);
    x = circshift(x,-1);

end

end