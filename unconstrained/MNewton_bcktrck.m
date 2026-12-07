function [xk, fk, xseq, tseq, gradfk_norm, k, btseq] = MNewton_bcktrck(x0, f, gradf, Hessf, kmax, hmax, tolgrad, alpha0, c1, rho, btmax,typstr)

% Function handle for the Armijo condition
farmijo = @(fk, alpha, gradfk, pk) fk + c1 * alpha * gradfk' * pk;

% Inizialization
n = length(x0); % Problem dimension

xk = x0; % Initial point
fk = f(xk); % Evaluate the function in xk 
g = gradf(xk); % Evaluate the gradient of f in xk 
H = Hessf(xk); % Evaluate the Hessian of f in xk 
gradfk_norm = norm(g); % Compute the norm of the gradient

xseq(:,1) = xk; % First point in the sequence
btseq = NaN; % If backtracking is not used btseq == NaN

tseq = zeros(1,kmax);

% If backtracking strategy is used print this advise and convert btseq to
% integers
if typstr == 'B'
    
    fprintf('Using backtracking strategy with parameters rho = %d and c = %d\n', rho, c1);
    btseq = 0; 

end


% Start iterations
for k = 1:kmax

    
    beta = norm(H,'fro')/(n/10); % Frobenius norm 


    % Modified Newton method
    % If min diagonal element of H is greater than zero it is possible that H is
    % positive definite, try tao_0 = 0;
    if all(min(diag(H))>0)

    
        tau0 = 0; 

    else 

        tau0 = beta*0.5;

    end
        
        tseq(k) = tau0; % Update taos sequence 
        B = H + tau0*speye(n); % Modified matrix 'close' to the Hessian
    
    % Try to find a positive definite matrix by updating the value of tau0
    % in maximum hmax iterations
    for h = 1:hmax
        
        try
            chol(B); % If chol works than B is positive definite, stop the cycle 
            break;
    
        catch
        
            tau0 = max(2*tau0,beta*0.5); % Reduce tao 
            tseq(:,h+1) = tau0; % Update taos sequence 
            B = H + tau0*speye(n); % Modified matrix 'close' to the Hessian

        end
    end
    
    % If the loops reack the maximum number of iterations without findind a
    % positive definite matrix print this warning.
    if h == hmax
        fprintf('Could not find a positive definited matrix in %d iteration. Try augmenting the hmax.\n', hmax)
        break;
    end


    % [pk, ~, ~, ~, ~] = pcg(B, -g); % Compute the descending direction pk with preconditioning
    pk = B\(-g); % Compute the descending direction pk without preconditioning
    
    alpha = alpha0; % Update alpha to his original value 
    xnew = xk + alpha * pk; % Compute the new point in the pk direction with step length alpha
    fnew = f(xnew); % Evaluate the function in the new point
   
    
    % Start backtracking strategy 
    if typstr == 'B'
               
        for b = 1:btmax
        
        % If Armijo condition is satisfied with the current value of alpha break the cycle
            if fnew <= farmijo(fk,alpha,g,pk)
                % If Armijo condition is satisfied on the first iteration
                % set counter = 0
                if b == 1
                    b = 0;
                end

                break;
            end

            alpha = rho * alpha; % Reduce the step length alpha by a factor rho
            xnew = xk + alpha * pk; % Update the new point with the modified alpha
            fnew = f(xnew); % Evaluate the function in the new point 
   
        end

    % Function that prints the the Armijo function and is tangent
    % hyperplane (optional)
    % printArmijo(xk,fk,g,pk,f,farmijo,alpha0,k) 

    end
    

    xk = xnew; % Update the new point
    fk = fnew; % Update the function
    g = gradf(xk); % Update the gradient
    H = Hessf(xk); % Update the Hessian
    % Store iterates every 10 iterations
    
    if n == 1e5
        
        if mod(k, 100) == 0
            xseq(:, ceil(k / 100)) = xk; % Store only every 10th iterate
        end

    end

    % xseq(:,k+1) = xk; % Update the points sequence 
    gradfk_norm = norm(g); % Compute the norm of the gradient

    % If backtracking strategy is used update the counter sequence for
    % backtracking
    if typstr == 'B'
        btseq(k) = b;
    end

    %If the stopping criterium is met end the loop 
    if gradfk_norm <= tolgrad
        disp('OK')
        break;
    end
    

end



% If the counter reaches value kmax print this warning
if k == kmax
    disp('Max iterations reached without finding opt solution')
end

end
