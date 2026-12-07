function [fk] = Problem81_sum(x)

n = length(x);

f1 = 0.5*(x(1)^2 - 1)^2;

x1 = x(1:n-1);
x2 = x(2:n);

fk = f1 + 0.5*sum((x1.^2 + log(x2) -1).^2);

end