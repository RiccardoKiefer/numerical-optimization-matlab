function [gradfk] = Problem82_Gradient(x)

n = length(x);
gradfk = zeros(n,1);

gradfk(1) = x(1) - sin(x(1))*(x(2) + cos(x(1)) - 1);
gradfk(n) = cos(x(n-1)) + x(n) - 1;

gradf = @(x) x(2) + cos(x(1)) - sin(x(2))*(x(3) + cos(x(2)) - 1) - 1;

for i = 2:n-1

    gradfk(i) = gradf(x);
    x = circshift(x,-1);

end

end