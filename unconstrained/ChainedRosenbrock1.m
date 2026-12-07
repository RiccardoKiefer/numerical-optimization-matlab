function [fk] = ChainedRosenbrock1(x)

n = length(x);
fk = 0;

M = 100;
f = @(x) (x(1)-1)^2 + M*(x(2)-x(1)^2)^2;

for i = 1:n-1

    fk = fk + f(x);
    x = circshift(x,-1);


end

end