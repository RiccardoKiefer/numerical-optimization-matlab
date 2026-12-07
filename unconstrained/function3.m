function [fk] = function3(x)

n = length(x);
fk = 0; 

for i = 1:n

    fk = fk + i*x(i)^2;

end

end