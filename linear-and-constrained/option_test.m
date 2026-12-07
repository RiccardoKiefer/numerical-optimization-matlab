[L1, U1] = ilu(KKT_matrix, struct('type', 'nofill'));
[L2, U2] = ilu(KKT_matrix, struct('type', 'ilutp', 'droptol', 1e-6));

[x1, flag1, relres1, iter1] = gmres(KKT_matrix, rhs, [], tol, 1000, L1, U1);
[x2, flag2, relres2, iter2] = gmres(KKT_matrix, rhs, [], tol, 1000, L2, U2);

disp(['GMRES with ILU(0): Iterations = ', num2str(iter1)]);
disp(['GMRES with ILUTP: Iterations = ', num2str(iter2)]);