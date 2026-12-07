function [x_opt, fval, iter] = nelderMeadCustom(func, x0, tol, maxIter)
    % Nelder-Mead custom implementation
    % Input:
    %   func - Function handle to minimize
    %   x0 - Initial guess (n x 1 vector)
    %   tol - Tolerance for convergence
    %   maxIter - Maximum number of iterations
    % Output:
    %   x_opt - Optimal solution
    %   fval - Function value at the optimum
    %   iter - Number of iterations performed
    
    % Constants for Nelder-Mead
    alpha = 1;    % Reflection coefficient
    gamma = 2;    % Expansion coefficient
    rho = 0.5;    % Contraction coefficient
    sigma = 0.5;  % Reduction coefficient
    
    % Initial simplex
    n = length(x0);
    simplex = [x0, x0 + diag(max(0.05, 0.05 * abs(x0)))]; % Initialize vertices
    fval = arrayfun(func, simplex); % Evaluate function at each vertex

    iter = 0;
    while iter < maxIter
        % Sort simplex based on function values
        [fval, idx] = sort(fval);
        simplex = simplex(:, idx);

        % Compute centroid of the simplex excluding the worst point
        centroid = mean(simplex(:, 1:end-1), 2);

        % Reflection
        x_r = centroid + alpha * (centroid - simplex(:, end));
        f_r = func(x_r);

        if f_r < fval(1) % Reflection improves over the best point
            % Expansion
            x_e = centroid + gamma * (x_r - centroid);
            f_e = func(x_e);

            if f_e < f_r
                simplex(:, end) = x_e;
                fval(end) = f_e;
            else
                simplex(:, end) = x_r;
                fval(end) = f_r;
            end
        elseif f_r < fval(end-1) % Reflection is better than second-worst
            simplex(:, end) = x_r;
            fval(end) = f_r;
        else % Contraction or reduction
            if f_r < fval(end) % Perform outside contraction
                x_c = centroid + rho * (x_r - centroid);
            else % Perform inside contraction
                x_c = centroid - rho * (centroid - simplex(:, end));
            end
            f_c = func(x_c);

            if f_c < fval(end)
                simplex(:, end) = x_c;
                fval(end) = f_c;
            else
                % Reduction: shrink the simplex towards the best point
                simplex(:, 2:end) = simplex(:, 1) + sigma * (simplex(:, 2:end) - simplex(:, 1));
                fval(2:end) = arrayfun(func, simplex(:, 2:end));
            end
        end

        % Check for convergence
        if max(abs(fval - mean(fval))) < tol
            break;
        end
        iter = iter + 1;
    end

    % Output results
    x_opt = simplex(:, 1);
    fval = fval(1);
end