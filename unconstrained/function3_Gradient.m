function [gradfk] = function3_Gradient(x)

n = length(x);
gradfk = zeros(n,1); 

c = (2*[1:n])';

gradfk = c.*x;

end