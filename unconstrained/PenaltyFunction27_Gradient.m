function [gradfk] = PenaltyFunction27_Gradient(x)

n = length(x);
gradfk = zeros(n,1);

c = 2*(norm(x)^2 - 0.25);
kt = 1e-5;

gradf = @(x) kt*x + c*x - kt;

gradfk(n) = c*x(n);

for i = 1:n-1

    gradfk(i) = gradf(x(i));

end

end