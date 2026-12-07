function y = KKT_matvec(x, Q, A)
    n = size(Q,1);
    m = size(A,1);
    x1 = x(1:n);
    x2 = x(n+1:end);
    
    % Compute the matrix-vector product without forming KKT_matrix
    y1 = Q * x1 + A' * x2;
    y2 = A * x1;
    
    y = [y1; y2];
end
