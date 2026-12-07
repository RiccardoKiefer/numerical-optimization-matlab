function [fk] = PenaltyFunction27_sum(x)

n = length(x);
M = 1e-5;

fn = 0.5*(norm(x)^2 - 0.25)^2;

x1 = x(1:n-1);

fk = fn + 0.5*sum((sqrt(M) * x1).^2);

end