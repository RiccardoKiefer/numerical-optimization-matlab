function [S, x_bar, k] = Nelder_Meads_plots(S0,f,rho,chi,gamma,sigma,n,kmax,toll,fig)

% Initial simplex
S = S0;

% Oriented length which will be used as stopping criterium
% for i = 1:n
%     
%     sigma0(i) = norm(S(:,i+1) - S(:,1));
% 
% end
% 
% sigma0 = max(sigma0);

% Alternative, compute the max element for each column so that we have a
% componentwise difference with the vertex x_1 for the n best directions.
% This avoids doing a for over n which encreases with the dimensionality of
% the problem.
sigma0 = norm(max(S(:,2:n+1) - S(:,1),[],2));

Setting for plotting the simpplex evolution (optional)
f2 = figure;
copyobj(allchild(fig), f2)
hold on
grid on
title('Simplex evolution')

% Start the iterative algorithm with kmax iteration
for k = 1:kmax
    
    % Compute the value of the function on the vertices of the simplex
    for i = 1:n+1
    
        Z(i) = f(S(:,i));

    end

    % Ordering fase
    [~, idx] = sort(Z); % Sort the n+1 function values in ascending order and save the indeces 
    best_idx = idx(1:n); % Those are the best n indeces i.e. the best n simplex vertices

    % Reflection fase
    x_bar = sum(S(:,best_idx),2)*1/n; % I.e. the centroid of the n best simplex vertices

    x_r = x_bar + rho*(x_bar - S(:,idx(n+1))); % The reflection of x_n+1, the worst simplex vertex, around x_bar

    l_cond = f(S(:,idx(1))) <= f(x_r); % Lower bound condition
    u_cond = f(S(:,idx(n))) > f(x_r); % Upper bound condition

    % If both conditions hold then accept x_r as the new simplex vertex
    % removing the previous worst x_n+1 vertex
    if and(l_cond,u_cond)
    
        fprintf('Algorithm reflected the point x_%d...\n', idx(n+1));

        S(:,idx(n+1)) = x_r;

    end



    % If lower condition doesn't hold then start the expansion fase in the
    % x_r direction
    if ~l_cond  % Expansion fase

        fprintf('Algorithm is going trougth the expansion fase in x_r direction...\n');

        x_e = x_bar + chi*(x_r - x_bar);

        if f(x_e) < f(x_r) % If the expansion is successfull i.e. f(x_e) < f(x_r) than accept x_e as the new simplex vertex
                           % removing the previous worst x_n+1 vertex

            S(:,idx(n+1)) = x_e;
    
        else               % Otherwise accept x_r as the new simplex vertex
                           % removing the previous worst x_n+1 vertex
        
            S(:,idx(n+1)) = x_r;

        end

    end


    % If upper condition doesn't hold then start the contrection fase
    if ~u_cond % Contraction fase

        fprintf('Algorithm is going trougth the contraction fase...\n');

        if Z(idx(n+1)) <= f(x_r) % If this condition holds than it's better tho contract the vertex x_n+1
                                 % towards x_bar

            fprintf('And is contracting the point x_%d\n', idx(n+1));

            x_c = x_bar - gamma*(x_bar - S(:,idx(n+1)));

        else % Otherwise contract the point x_r toward x_bar

            fprintf('And is contracting the point x_r\n');

            x_c = x_bar - gamma*(x_bar - x_r);

        end

        % If the contraction is successfull i.e. f(x_c) < f(x_n+1) accept
        % x_c as the new simplex vertex removing x_n+1
        if f(x_c) < Z(idx(n+1))

            S(:,idx(n+1)) = x_c;

        else % Shrinkage phase, shrink all the simple vertices around the best vertex x_1

            fprintf('Algorithm is going trougth the shrinkage fase around the best point x_%d...\n', idx(1));

            for j = idx(2:end)

                S(:,j) = S(:,idx(1)) + sigma*(S(:,j) - S(:,idx(1)));
        
            end
    
        end


    end
    
    % Plot new simplex 
    scatter(x_bar(1),x_bar(2), 24,'k','filled');

    figure(f2);
    hold on

    for i = 1:n+1
  
        scatter(S(1,i),S(2,i), 24, 'r','filled');

        for j = 3:-1:i+1
        
            plot([S(1,i), S(1,j)], [S(2,i), S(2,j)], 'b--', 'LineWidth', 0.6);
    
        end

    
    end

    % Save the figure (optional)
    % filename = sprintf('Simplex Evolution_%d.png', k);
    % saveas(gcf, filename, 'jpg'); 
    
    % Compute oriented length of the simlex at the k-th iteration 
    % for i = 1:n
    %         
    %   sigmak(i) = norm(S(:,i+1) - S(:,1));
    %         
    % end
    %     
    % sigmak = max(sigmak);
    
    % Same as sigma0
    sigmak = norm(max(S(:,2:n+1) - S(:,1),[],2));
    
    % If stopping criterium is met, stop the algorithm
    if sigmak < toll*sigma0
       
        break;
    end
        
end

% If the counter reaches value kmax print this warning
if k == kmax
    disp('Max iterations reached without finding opt solution')
end

end