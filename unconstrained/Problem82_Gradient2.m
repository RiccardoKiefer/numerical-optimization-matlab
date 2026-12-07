function [gradfk] = Problem82_Gradient2(x)

n = length(x);
gradfk = zeros(n,1);

for i = 1:n
    if i == 1
        % First element
        gradfk(i) = x(i) - sin(x(i))*(x(i+1) + cos(x(i)) - 1);
    elseif i == n
        % Last element
        gradfk(i) = cos(x(i-1)) + x(i) - 1;
    else
        % Middle elements
        gradfk(i) = x(i) + cos(x(i-1)) - sin(x(i))*(x(i+1) + cos(x(i)) - 1) - 1;
    end
end

end

