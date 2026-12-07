function [fk] = ChainedRosenbrock1_sum(x)

n = length(x);
M = 100;

x1 = x(1:n-1);
x2 = x(2:n);

fk = sum(M * (x2 - x1.^2).^2 + (1 - x1).^2);


end