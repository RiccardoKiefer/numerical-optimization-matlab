function [fk] = PenaltyFunction27(x)

n = length(x);
fk = 0;

M = 1e-5;
f = @(x) sqrt(M)*(x - 1);
fn = norm(x)^2 - 0.25;

for i = 1:n-1

    fk = fk + 0.5*(f(x(i))^2);

end

fk = fk + 0.5*(fn^2);

end