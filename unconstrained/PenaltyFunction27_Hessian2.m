function [Hessfk] = PenaltyFunction27_Hessian2(x)

n = length(x);
d = zeros(n,1);
c = 2*ones(1,n);

Hessfk = zeros(n);

kt = 0.49999;

for i = 1:n-1
    
    d(i) = c*(x.^2) + 4*(x(i)^2) -kt;

    for j = i+1:n

        Hessfk(i,j) = 4*x(i)*x(j);
        Hessfk(j,i) = Hessfk(i,j);
    
    end

end

d(n) = c*(x.^2) + 4*(x(n)^2) - 0.5;

Hessfk = Hessfk + diag(d);

end

