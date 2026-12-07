function [fk] = Problem82(x)

n = length(x);

fk = 0.5*x(1)^2;

f = @(x) cos(x(1)) + x(2) - 1;

for i = 2:n

    fk = fk + 0.5*f(x)^2;
    x = circshift(x,-1);

end

end