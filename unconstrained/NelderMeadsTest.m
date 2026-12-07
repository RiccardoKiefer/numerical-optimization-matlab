
% Starting point
n = 1e2;
x0 = zeros(n,1);
% x0 = 0.5*ones(n,1);
% x0 = [1:n]';
% x0 = rand(n,1);
% x0 = ones(n,1);
% odd_idx = 1:2:n;
% even_idx = 2:2:n;
% x0(odd_idx) = 1.2*x0(odd_idx);
% x0(even_idx) = 0.5*x0(even_idx);
% x0 = zeros(n,1);
% even_idx = 2:2:n;
% x0(even_idx) = x0(even_idx) +1;

%Objective functions 

%Chained Rosenbrock, problem 1
% f = @(x) ChainedRosenbrock1_sum(x);
% gradf = @(x) ChainedRosenbrock1_Gradient(x);
% Hessf = @(x) ChainedRosenbrock1_Hessian(x);

%Penalty function, problem 27
% f = @(x) PenaltyFunction27_sum(x);
% gradf = @(x) PenaltyFunction27_Gradient(x);
% Hessf = @(x) PenaltyFunction27_Hessian(x);

%Problem 82
f = @(x) Problem82_sum(x);
gradf = @(x) Problem82_Gradient(x);
Hessf = @(x) Problem82_Hessian(x);

fprintf('-----NELDER MEADS ALGHORITHM-----\n');

% Setting adaptive parameters

rho = 1; % Reflection parameter
chi = 1+2/n; % Expanction parameter
gamma = 0.75 - 1/(2*n); % Contraction parameter
sigma = 1 - 1/n; % Shrinkage parameter

% nc = 2*(9 + floor((n - 1)/5));
% rho = 1 + cos((nc - 1)*pi/(2*nc)); % Reflection parameter
% chi = 1+ cos((nc - 3)*pi/(2*nc)); % Expanction parameter
% gamma = 1 + cos((nc + 5)*pi/(2*nc)); % Contraction parameter
% sigma = 1 + cos((nc + 3)*pi/(2*nc)); % Shrinkage parameter



kmax = 1000000; % Maximum number of iterations
h = 1; % Stepsize for the initial simplex size
toll = 1e-6; % Tollerance




% Initialize variables
execution_times = zeros(1, n-1);
number_iter = zeros(1, n-1);

for run = 2:n
    
    % Get the standard basis vectors and the n+1 axis-alligned simplex vertices with step length h
    x0 = 0.5*ones(run,1);
    E = eye(run);
    x_v = x0 + h * E;

    % Building initial simplex with n+1 vertices from starting point x0
    S0 = [x0, x_v];

    tic;
    [S0, x_bar, k] = Nelder_Meads(S0, f, rho, chi, gamma, sigma, run, kmax, toll);
    execution_times(run-1) = toc;
    number_iter(run-1) = k;

end

f1 = figure;
plot(2:n,execution_times,'r-.')
grid on
xlabel('n')
ylabel('iter. time (s)')


f2 = figure;
figure;
semilogy(2:n,number_iter,'b-.')
grid on
xlabel('n')
ylabel('n. iter.')

