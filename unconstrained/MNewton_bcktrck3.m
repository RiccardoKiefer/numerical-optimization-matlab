function [xk, fk, xseq, tseq, gradfk_norm, k, btseq] = MNewton_bcktrck3(x0, f, gradf, Hessf, kmax, hmax, tolgrad, alpha0, c1, rho, btmax, typstr)
    % Function handle for the Armijo condition
    farmijo = @(fk, alpha, gradfk, pk) fk + c1 * alpha * gradfk' * pk;

    % Initialization
    n = length(x0); % Problem dimension
    xk = x0; % Initial point
    fk = f(xk); % Evaluate the function at xk
    g = gradf(xk); % Evaluate the gradient at xk
    H = Hessf(xk); % Evaluate the Hessian at xk
    gradfk_norm = norm(g); % Norm of the gradient
    xseq = zeros(n, kmax); % Preallocate sequence of iterates
    xseq(:,1) = xk; % First point in the sequence
    tseq = zeros(1, kmax); % Preallocate tau sequence
    btseq = NaN(1, kmax); % Preallocate backtracking steps sequence

    % Display backtracking parameters if applicable
    if strcmp(typstr, 'B')
        fprintf('Using backtracking strategy with parameters rho = %.2f and c1 = %.2f\n', rho, c1);
    end

    % Start iterations
    for k = 1:kmax
        % Attempt Cholesky decomposition to check positive definiteness
        tau = 0;
        for h = 1:hmax
            try
                % Adjust Hessian with tau for positive definiteness
                [R, p] = chol(H + tau * eye(n));
                if p == 0
                    % Successful decomposition
                    break;
                end
            catch
                % Increase tau if decomposition fails
                tau = max(2 * tau, norm(H, 'fro') * 0.5);
            end
        end

        if h == hmax
            warning('Could not find a positive definite matrix in %d iterations. Consider increasing hmax.', hmax);
            break;
        end

        % Solve for descent direction using PCG
        [pk, ~] = pcg(@(v) (H + tau * eye(n)) * v, -g);

        % Backtracking line search
        alpha = alpha0;
        for bt = 1:btmax
            xnew = xk + alpha * pk;
            fnew = f(xnew);
            if fnew <= farmijo(fk, alpha, g, pk)
                break;
            end
            alpha = rho * alpha;
        end

        % Update variables for next iteration
        xk = xnew;
        fk = fnew;
        g = gradf(xk);
        H = Hessf(xk);
        gradfk_norm = norm(g);
        xseq(:, k+1) = xk;
        tseq(k) = tau;
        btseq(k) = bt;

        % Check termination criterion
        if gradfk_norm <= tolgrad
            fprintf('Convergence achieved at iteration %d.\n', k);
            xseq = xseq(:, 1:k+1); % Trim unused preallocated space
            tseq = tseq(1:k);
            btseq = btseq(1:k);
            return;
        end
    end

    warning('Maximum iterations reached without convergence.');
    xseq = xseq(:, 1:k); % Trim unused preallocated space
    tseq = tseq(1:k);
    btseq = btseq(1:k);
end