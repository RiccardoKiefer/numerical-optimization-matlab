function [Hessfk] = Problem82_Hessian3(x)

n = length(x);
d = zeros(n,1);
nd = zeros(n-1,1);

%Create functions handle of the Hessian for this particular function
Hessf_d = @(x1, x2)  sin(x1)^2 - cos(x1)*(x2 + cos(x1) - 1) + 1;
Hessf_nd = @(x1) -sin(x1); 

for i = 1:n
    
    if i == n
        d(i) = 1;
        break;
    end
    
    d(i) = Hessf_d(x(i), x(i+1));
    nd(i) = Hessf_nd(x(i));


end

% Construct sparse tridiagonal Hessian
Hessfk = spdiags([[nd; 0], d, [0; nd]], [-1, 0, 1], n, n);

end