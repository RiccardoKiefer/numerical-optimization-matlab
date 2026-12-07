function [Hessfk] = Problem82_Hessian(x)

n = length(x);
d = zeros(n,1);
nd = zeros(n-1,1);

%Create functions handle of the Hessian for this particular function
Hessf_d = @(x)  sin(x(1))^2 - cos(x(1))*(x(2) + cos(x(1)) - 1) + 1;
Hessf_nd = @(x) -sin(x(1)); 

%Adjust for the last element
d(n) = 1;


for i = 1:n-1
    
    d(i) = Hessf_d(x);
    nd(i) = Hessf_nd(x);
    x = circshift(x,-1);

end

Hessfk = diag(d) + diag(nd,1) + diag(nd,-1);

end