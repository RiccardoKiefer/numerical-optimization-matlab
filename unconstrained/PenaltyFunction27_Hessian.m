function [Hessfk] = PenaltyFunction27_Hessian(x)

n = length(x);
d = zeros(n,1);
c = zeros(1,n);

Hessfk = zeros(n);

c(1) = 6;
c(2:n) = 2;
kt = 0.49999;

Hessf_d = @(x,c) c*(x.^2) - kt;

for i = 1:n-1
    
    d(i) = Hessf_d(x,c);
    c = circshift(c,1);

    for j = i+1:n

        Hessfk(i,j) = 4*x(i)*x(j);
        Hessfk(j,i) = Hessfk(i,j);
    
    end

end

d(n) = Hessf_d(x,c) + kt - 0.5;

Hessfk = Hessfk + diag(d);

end

