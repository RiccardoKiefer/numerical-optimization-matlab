function printArmijo(xk,fk,g,pk,f,farmijo,alpha0,k)

alpha = linspace(0,alpha0);

xnew = xk + alpha(1:end).* pk;

for i = 1:length(alpha)
    
   far(i) = farmijo(fk,alpha(i),g,pk);
   fnew(i) = f(xnew(:,i));

end

figure;
semilogy(alpha,far,alpha,fnew,'LineWidth',1.5)
grid on
xlabel('alpha')
ylabel('y')

% Save the figure
% filename = sprintf('Armijo_%d.png', k);
% saveas(gcf, filename, 'jpg'); 

% Optionally, close the figure after saving
% close(gcf);

end