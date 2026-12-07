function [fk] = Problem75_sum(x)

n = length(x);

f1 = 0.5*(x(1) - 1)^2;

k = 1:n-1;
k = 10*k';

x1 = x(1:n-1);
x2 = x(2:n);

fk = f1 + 0.5*sum((k.*((x2 - x1).^2)).^2);

end