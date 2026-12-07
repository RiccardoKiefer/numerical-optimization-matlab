function [xk, fk, xseq, tseq, gradfk_norm, k, btseq] = ...
    MNewton_bcktrck_findiff(x0, f, Hessf, kmax, hmax, tolgrad, ...
                        alpha0, c1, rho, btmax, typstr, h)
% MNEWTON_BCKTRCK_OPT 
% A modified Newton method with optional backtracking line search
% and robust Hessian correction for ensuring positive-definiteness.
%
% INPUTS:
%   x0       : Initial guess (n-dimensional).
%   f        : Function handle for objective.
%   gradf    : Function handle for gradient.
%   Hessf    : Function handle for Hessian.
%   kmax     : Maximum number of iterations.
%   hmax     : Maximum modifications to Hessian (tau updates).
%   tolgrad  : Tolerance for norm of gradient as stopping criterion.
%   alpha0   : Initial step size for line search.
%   c1       : Armijo parameter (0 < c1 < 1).
%   rho      : Factor for reducing alpha in backtracking (0 < rho < 1).
%   btmax    : Maximum backtracking iterations.
%   typstr   : 'B' to use backtracking, otherwise no line search.
%
% OUTPUTS:
%   xk           : Last iterate found.
%   fk           : Function value at xk.
%   xseq         : Sequence of iterates (stored columns).
%   tseq         : Sequence of tau values used in Hessian mod.
%   gradfk_norm  : Norm of the gradient at the final iteration.
%   k            : Number of iterations performed.
%   btseq        : Number of backtracking steps at each iteration.

    % Armijo condition function handle
    armijo = @(fk, alpha, gradfk, pk) fk + c1 * alpha * (gradfk' * pk);

    % Initialization
    xk = x0;               % Current iterate
    fk = f(xk);            % Function value at xk
    gk = findiff_grad(f,xk,h, 'fw');        % Gradient at xk computed using finite difference method
    Hk = Hessf(xk);        % Hessian at xk 
    gradfk_norm = norm(gk);
    
    n = length(x0);
    
    % Store sequences
    xseq = xk;             % First column is initial guess
    tseq = zeros(1, kmax); % Will store tau values
    btseq = NaN;           % By default, if not backtracking, remains NaN
    
    if typstr == 'B'
        fprintf('Using backtracking with rho = %.2g and c1 = %.2g\n', rho, c1);
        btseq = zeros(1, kmax); % track backtracking steps
    end
    
    % Start the iteration
    for k = 1 : kmax
        
        % Try Cholesky on the Hessian directly (often cheaper than checking diagonals)
        % If it fails, we will attempt modifications.
        tau = 0;
        try
            chol(Hk);  % If this works, Hk is PD => tau stays 0
        catch
            % Attempt to find tau to make Hk + tau*I positive-definite
            beta = norm(Hk, 'fro')/(n/10);
            tau = max(tau, 0.5 * beta);
            
            for h = 1 : hmax
                B = Hk + tau * speye(n);
                try
                    chol(B);
                    break; % Found PD => break
                catch
                    tau = max(2 * tau, 0.5 * beta); 
                end
            end
            
            if h == hmax
                % Could not find a PD matrix
                warning('Could not find PD matrix in %d modifications. Try increasing hmax.', hmax);
                break;
            end
        end
        
        % Once we have tau, define the PD matrix B
        B = Hk + tau * speye(n);
        tseq(k) = tau;  % Store the tau used

        % Compute the descent direction (no preconditioner)
        pk = -B \ gk;

        % Backtracking or constant alpha
        alpha = alpha0;
        if typstr == 'B'
            ftrial = f(xk + alpha * pk);
            bt_counter = 0;
            while (ftrial > armijo(fk, alpha, gk, pk)) && (bt_counter < btmax)
                alpha = rho * alpha;
                ftrial = f(xk + alpha * pk);
                bt_counter = bt_counter + 1;
            end
            btseq(k) = bt_counter;
        else
            % If no backtracking, take alpha = alpha0
            ftrial = f(xk + alpha * pk);
        end

        % Update iterates
        xk = xk + alpha * pk;
        fk = ftrial;
        gk = findiff_grad(f,xk,h, 'fw');
        Hk = Hessf(xk); 
        
        gradfk_norm = norm(gk);

        if n == 1e5
        
            if mod(k, 100) == 0
                xseq(:, ceil(k / 100)) = xk; % Store only every 10th iterate
            end
        
        else

        % Store the new iterate (depending on user preference, you might store only some)
        xseq(:, k+1) = xk;

        end

        % Stopping criterion
        if gradfk_norm <= tolgrad
            fprintf('Converged at iteration %d: ||grad f(x)|| = %.2e\n', k, gradfk_norm);
            break;
        end
    end
    
    % If we reached kmax without break
    if k == kmax && gradfk_norm > tolgrad
        warning('Reached max iterations without meeting gradient tolerance.');
    end
    
    % Trim unused parts of xseq, tseq, btseq
    xseq  = xseq(:, 1:k+1);
    tseq  = tseq(1:k);
    if typstr == 'B'
        btseq = btseq(1:k);
    end
end


function [gradfx] = findiff_grad(f, x, h, type)
%
% function [gradf] = findiff_grad(f, x, h, type)
%
% Function that approximate the gradient of f in x (column vector) with the
% finite difference (forward/centered) method.
%
% INPUTS:
% f = function handle that describes a function R^n->R;
% x = n-dimensional column vector;
% h = the h used for the finite difference computation of gradf
% type = 'fw' or 'c' for choosing the forward/centered finite difference
% computation of the gradient.
%
% OUTPUTS:
% gradfx = column vector (same size of x) corresponding to the approximation
% of the gradient of f in x.

gradfx = zeros(size(x));

switch type
    case 'fw'
        for i=1:length(x)
            xh = x;
            xh(i) = xh(i) + h;
            gradfx(i) = (f(xh) - f(x))/ h;
            % ALTERNATIVELY (no xh)
            % gradf(i) = (f([x(1:i-1); x(i)+h; x(i+1:end)]) - f(x))/h;
        end
    case 'c'
        for i=1:length(x)
            xh_plus = x;
            xh_minus = x;
            xh_plus(i) = xh_plus(i) + h;
            xh_minus(i) = xh_minus(i) - h;
            gradfx(i) = (f(xh_plus) - f(xh_minus))/(2 * h);
            % ALTERNATIVELY (no xh_plus and xh_minus)
            % gradf(i) = ((f([x(1:i-1); x(i)+h; x(i+1:end)]) - ...
            %     f([x(1:i-1); x(i)-h; x(i+1:end)]))/(2*h);
        end
    otherwise % repeat the 'fw' case
        for i=1:length(x)
            xh = x;
            xh(i) = xh(i) + h;
            gradfx(i) = (f(xh) - f(x))/h;
            % ALTERNATIVELY (no xh)
            % gradf(i) = (f([x(1:i-1); x(i)+h; x(i+1:end)]) - f(x))/h;
        end
end


end
