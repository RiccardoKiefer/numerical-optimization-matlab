function fk = fun(x)

n = length(x);

fk = sum(x.^2) - sum(x(1:n-1).*x(2:n)) + sum(x);


end