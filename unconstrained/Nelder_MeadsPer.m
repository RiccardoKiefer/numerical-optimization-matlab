function [S, x_bar, k, r, e, c, s] = Nelder_MeadsPer(S0,f,rho,chi,gamma,sigma,n,kmax,toll)

% Initial simplex
S = S0;

% % Oriented length which will be used as stopping criterium
differences = S(:, 2:end) - S(:, 1);  % Differences between each column and the first column
sigma0 = max(vecnorm(differences));  % Find the maximum norm

Z = zeros(n+1,1);

%initializate counters
r = 0;
e = 0;
c = 0;
s = 0;

% Start the iterative algorithm with kmax iteration
for k = 1:kmax
    
    % Compute the value of the function on the vertices of the simplex
%     for i = 1:n+1
%         
%         Z(i) = f(S(:, i));
%    
%     end
    
    Z = arrayfun(@(i) f(S(:, i)), 1:n+1);

    % Ordering fase
    [~, idx] = sort(Z); % Sort the n+1 function values in ascending order and save the indeces 
    best_idx = idx(1:n); % Those are the best n indeces i.e. the best n simplex vertices

    x = normrnd(0,1,[1,n])';
    v = x/norm(x);
    delta_c = 0.1*v*norm(S(:, n+1) - S(:, 1));

    % Reflection fase
    x_bar = sum(S(:,best_idx),2)*1/n; % I.e. the centroid of the n best simplex vertices
    x_barPer = x_bar + delta_c;

    x_r = x_barPer + rho*(x_barPer - S(:,idx(n+1))); % The reflection of x_n+1, the worst simplex vertex, around x_barPer (perturbated centroid)

    l_cond = f(S(:,idx(1))) <= f(x_r); % Lower bound condition
    u_cond = f(S(:,idx(n))) > f(x_r); % Upper bound condition

    % If both conditions hold then accept x_r as the new simplex vertex
    % removing the previous worst x_n+1 vertex
    if and(l_cond,u_cond)
    
        S(:,idx(n+1)) = x_r;
        r = r+1;

    end



    % If lower condition doesn't hold then start the expansion fase in the
    % x_r direction
    if ~l_cond  % Expansion fase

        x_e = x_barPer + chi*(x_r - x_barPer);

        if f(x_e) < f(x_r) % If the expansion is successfull i.e. f(x_e) < f(x_r) than accept x_e as the new simplex vertex
                           % removing the previous worst x_n+1 vertex

            S(:,idx(n+1)) = x_e;
            e = e+1;
    
        else               % Otherwise accept x_r as the new simplex vertex
                           % removing the previous worst x_n+1 vertex
        
            S(:,idx(n+1)) = x_r;
            r = r+1;

        end

    end


    % If upper condition doesn't hold then start the contrection fase
    if ~u_cond % Contraction fase

        if Z(idx(n+1)) <= f(x_r) % If this condition holds than it's better tho contract the vertex x_n+1
                                 % towards x_bar

            x_c = x_bar - gamma*(x_bar - S(:,idx(n+1)));

        else % Otherwise contract the point x_r toward x_bar

            x_c = x_bar - gamma*(x_bar - x_r);

        end

        % If the contraction is successfull i.e. f(x_c) < f(x_n+1) accept
        % x_c as the new simplex vertex removing x_n+1
        if f(x_c) < Z(idx(n+1))

            S(:,idx(n+1)) = x_c;
            c = c+1;

        else % Shrinkage phase, shrink all the simple vertices around the best vertex x_1

            for j = idx(2:end)

                S(:,j) = S(:,idx(1)) + sigma*(S(:,j) - S(:,idx(1)));
        
            end

            s = s+1;
    
        end


    end
    
    % Compute oriented length of the simlex at the k-th iteration 
    differences = S(:, 2:end) - S(:, 1);  % Differences between each column and the first column
    sigmak = max(vecnorm(differences));  % Find the maximum norm

    % If stopping criterium is met, stop the algorithm
    if  sigmak < toll*sigma0
       
        break;
    end
        
end

% If the counter reaches value kmax print this warning
if k == kmax
    disp('Max iterations reached without finding opt solution')
end
