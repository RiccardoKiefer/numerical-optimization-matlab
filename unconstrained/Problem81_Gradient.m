function [gradfk] = Problem81_Gradient(x)

n = length(x);
gradfk = zeros(n,1);

gradfk(1) = 2*x(1)*(2*x(1)^2 + log(x2) - 2*x(1));
gradfk(n) = (x(n-1)^2 + log(x(n)) - 1)/x(n);

gradf = @(x) (x(1)^2 + log(x(2)) - 1)/x(2) + 2*(x(2)^3 + log(x(3)) - x(2));

for i = 2:n-1

    gradfk(i) = gradf(x);
    x = circshift(x,-1);

end

end