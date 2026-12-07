function [gradfk] = ChainedRosenbrock1_Gradient(x)

n = length(x);
gradfk = zeros(n,1);

gradfk(1) = 2*x(1) - 400*x(1)*(x(2) - x(1)^2) - 2;
gradfk(n) = -200*(x(n-1)^2 - x(n));

gradf = @(x) -200*x(1)^2 + 202*x(2) - 400*x(2)*(x(3) - x(2)^2) - 2;

for i = 2:n-1

    gradfk(i) = gradf(x);
    x = circshift(x,-1);

end

end