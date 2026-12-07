clc;
clear;
close all;

%% Problem Setup
% Given parameters
student_ids = [301286, 302642];
rng(min(student_ids)); % Set random seed
epsilon = rand(); % Generate a random epsilon in (0,1)

% Define problem dimensions
n_values = [2, 2*10^3, 2*10^4, 2*10^5];
K_values = [1, 100, 500, 1000];

for idx = 1:length(n_values)
    n = n_values(idx);
    K = K_values(idx);

    % Define Quadratic Problem: 
    Q = 2 * eye(n);
    Q = Q - diag(ones(n-1,1),1) - diag(ones(n-1,1),-1); % Adjust for given formulation
    c = ones(n,1);
    
    % Define Constraint Matrix A
    m = K;
    A = zeros(m, n);
    
    for i = 1:K
        A(i, i:K:end) = 1;
    end
    
    b = epsilon * ones(m,1); % Right-hand side

    %% Solve using KKT System (Direct Solver)
    fprintf('Solving for n = %d, K = %d\n', n, K);
    
    % KKT Matrix
    KKT_matrix = [Q, A'; A, zeros(m,m)];
    rhs = [-c; b];
    
    % Direct solver
    sol_direct = KKT_matrix \ rhs;
    x_direct = sol_direct(1:n);
    
    %% Solve using Iterative Solver (Preconditioning and Without)
    tol = 1e-6;
    max_iter = 500;
    
    % Without Preconditioning
    x0 = zeros(n+m,1);
    [sol_iter, flag] = gmres(KKT_matrix, rhs, [], tol, max_iter);
    x_iter = sol_iter(1:n);
    
    % With Preconditioning (ILU)
    [L, U] = ilu(sparse(KKT_matrix));
    [sol_iter_pre, flag_pre] = gmres(KKT_matrix, rhs, [], tol, max_iter, L, U);
    x_iter_pre = sol_iter_pre(1:n);

    %% Schur Complement Approach
    S = A * (Q \ A');
    rhs_schur = b - A * (Q \ c);
    lambda_schur = S \ rhs_schur;
    x_schur = Q \ (-c + A' * lambda_schur);
    
    %% Null Space Method
    Z = null(A); % Compute a basis for the null space of A
    x_particular = A \ b; % Compute a particular solution
    
    QZ = Z' * Q * Z;
    rhs_null = -Z' * (Q * x_particular + c);
    v = QZ \ rhs_null;
    x_null = Z * v + x_particular;

    %% Display Results
    fprintf('Solution (Direct KKT): Norm = %.6f\n', norm(x_direct));
    fprintf('Solution (Iterative KKT without Preconditioning): Norm = %.6f\n', norm(x_iter));
    fprintf('Solution (Iterative KKT with Preconditioning): Norm = %.6f\n', norm(x_iter_pre));
    fprintf('Solution (Schur Complement): Norm = %.6f\n', norm(x_schur));
    fprintf('Solution (Null Space Method): Norm = %.6f\n', norm(x_null));

    %% Visualization for n=2, K=1
    if n == 2 && K == 1
        figure;
        hold on;
        plot(1:n, x_direct, 'ro-', 'DisplayName', 'Direct KKT');
        plot(1:n, x_iter, 'bs-', 'DisplayName', 'Iterative KKT (No Precond)');
        plot(1:n, x_iter_pre, 'g*-', 'DisplayName', 'Iterative KKT (Precond)');
        plot(1:n, x_schur, 'mo-', 'DisplayName', 'Schur Complement');
        plot(1:n, x_null, 'c+-', 'DisplayName', 'Null Space');
        xlabel('Index');
        ylabel('Solution x');
        title('Comparison of Solution Methods for n=2, K=1');
        legend show;
        hold off;
    end
end