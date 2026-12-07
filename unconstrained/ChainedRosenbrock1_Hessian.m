function [Hessfk] = ChainedRosenbrock1_Hessian(x)

n = length(x);
d = zeros(n,1);
nd = zeros(n-1,1);


%Create functions handle of the Hessian for this particular function
Hessf_d = @(x)  1200*x(1)^2  -400*x(2) + 202;  
Hessf_nd = @(x) -400*x(1);
Hess_nn = 200;

%Adjust for the first element
d(1) = Hessf_d(x) - 200;


for i = 1:n-1
    
    nd(i) = Hessf_nd(x);
    x = circshift(x, -1);
    d(i+1) = Hessf_d(x);

end

d(n) = Hess_nn;

Hessfk = diag(d) + diag(nd,1) + diag(nd,-1);

end

