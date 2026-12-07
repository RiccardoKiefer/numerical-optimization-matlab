clear all
close all
clc


%% Function declaration and domain initialization

n = 2; %Problem dimension
syms ('x_sym', [n 1])

% Create a symbolic expression for the function
f_sym = 100*(x_sym(2) - x_sym(1)^2)^2 + (1 - x_sym(1))^2;

% Calculate the gradient and the Hessian of the function with respect to x and y
grad_f = gradient(f_sym, x_sym);

% Calculate the Hessian matrix
hessian_f = hessian(f_sym, x_sym);

% Create function handles for the function, its gradient and its Hessian
f = matlabFunction(f_sym, 'vars', {x_sym});
gradf = matlabFunction(grad_f, 'vars', {x_sym});
Hessf = matlabFunction(hessian_f, 'vars', {x_sym});


% Initial domain 
% x = linspace(-2.5,2.5);
% y = linspace(-2.5,2.5);


% Starting point
x0 = [1.2; 1.2];

% Different values if initial domain is not square
% m1 = length(x);
% m2 = length(y); 


% Only to plot Z (optional)
% [X, Y] = meshgrid(x, y);
% g = @(x,y) 100*(y - x.^2).^2 + (1 - x).^2;
% Z = g(X,Y);

% Real minimun and real arg min
% r_min = 0;
% r_argmin = [1; 1];

% gradZ = gradf(X,Y);
% HessZ = Hessf(X,Y);

% figure;
% hold on
% contour3(X,Y,Z,100)
% z = surf(X,Y,zeros(m2,m1), 'FaceAlpha',0.1,'FaceColor', [0 1 1]);
% z.EdgeColor = 'none';
% hold off




%% NELDER_MEADS

% Optional
% f1 = figure;
% hold on
% grid on
% title('Initial simplex')
% xlim([min(x) max(x)])
% ylim([min(y) max(y)])

% contour3(X,Y,Z,100)
% z = surf(X,Y,zeros(m2,m1), 'FaceAlpha',0.1,'FaceColor', [0 1 1]);
% z.EdgeColor = 'none';

% Setting parameters
rho = 1; % Reflection parameter
chi = 2; % Expanction parameter
gamma = 0.5; % Contraction parameter
sigma = 0.5; % Shrinkage parameter
kmax = 10000; % Maximum number of iterations
h = 1; % Stepsize for the initial simplex size
toll = 1e-8; % Tollerance

% Get the standard basis vectors and the n+1 axis-alligned simplex vertices with step length h
E = eye(n);
x_v = x0 + h * E;

% Building initial simplex with n+1 vertices from starting point x0
S0 = [x0, x_v];

% Plot initial simplex (optional)
% for i = 1:n
%     
%     scatter(S0(1,1), S0(2,1), 24,'k','filled')
%     scatter(S0(1,i+1), S0(2,i+1), 24,'r','filled');
% 
%     A = sprintf('x_0');
%     B = sprintf('x_%d',i+1);
%     
%     c1 = cellstr(A);
%     c2 = cellstr(B);
%     
%     dx = 0.1; dy = 0.1; % Displacement so the text does not overlay the data points
%     
%     t1 = text(S0(1,1)+dx, S0(2,1)+dy, c1);
%     t2 = text(S0(1,i+1)+dx, S0(2,i+1)+dy, c2);
% 
%     for j = 3:-1:i+1
%         
%         plot([S0(1,i), S0(1,j)], [S0(2,i), S0(2,j)], 'k-', 'LineWidth', 1);
%     
%     end
% 
%     
% end
% 
% hold off

fprintf('-----NELDER MEADS ALGHORITHM-----\n');
fprintf('\n');

tic
% Function that implements the Nelder Mead method
[S, x_bar, k] = Nelder_Meads(S0,f,rho,chi,gamma,sigma,n,kmax,toll);

fprintf('\n\n');
fprintf('Number of iterations: %d\n', k);
fprintf('Min = %.20f\n', f(S(:,n+1)));
fprintf('Argmin = (%.20f, %.20f)\n',S(:,n+1));
toc
fprintf('\n');


%% Modified Newton method

kmax = 100000; % Maximum number of iterations for the modified Newton method
hmax = 100; % Maximum number of iterations for finding the positive definite matrix closer to the Hessian
btmax = 1000; % Maximum number of iterations for the backtracking strategy
rho = 0.95; % Parameter for the alpha reduction while using backtracking strategy
c1 = 1e-4; % Coefficent of the Armijo function
tolgrad = 1e-6; % Tollerance for the norm of the gradient is used as stopping criterium
alpha0 = 1; % Initial value of step length alpha
hMF = 1e-3;

fprintf('-----MODIFIED NEWTON METHOD WITH BACKTRACKING STRATEGY-----\n')
fprintf('\n');

tic
% Function that implements the modified Newton method, if the last input is
% the string 'B' than the also a backtracking strategy for the evaluation of
% alpha is used otherwise backtracking is not used and the step length
% remains constant
[xk, fk, xseq, tseq, gradfk_norm, k, btseq] = MNewton_bcktrck(x0,f,gradf,hMF,kmax,hmax,tolgrad,alpha0,c1,rho,btmax,'B');

fprintf('\n\n');
fprintf('Number of iterations: %d\n', k);
fprintf('Min = %.20f\n', fk);
fprintf('Argmin = (%.20f, %.20f)\n',xk(1),xk(2));
toc
fprintf('\n')

% Plot the xseq with the function levels set (optional)
% figure;
% hold on
% grid on
% xlim([min(x) max(x)])
% ylim([min(y) max(y)])
% 
% scatter(xseq(1,1),xseq(2,1), 16, 'k','filled');
% scatter(xseq(1,2:end),xseq(2,2:end), 16, 'r','filled');
% plot(xseq(1,:),xseq(2,:))
% contour3(X,Y,Z,150)
% z = surf(X,Y,zeros(m2,m1), 'FaceAlpha',0.1,'FaceColor', [0 1 1]);
% z.EdgeColor = 'none';



