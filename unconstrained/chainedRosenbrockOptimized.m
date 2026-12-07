function [f, g, H] = chainedRosenbrockOptimized(x)
    % Funzione di Rosenbrock "chained" ottimizzata
    % Input:
    %   x - Vettore colonna delle variabili (n x 1)
    % Output:
    %   f - Valore della funzione
    %   g - Gradiente (n x 1)
    %   H - Matrice Hessiana sparsa (n x n)

    % Dimensione del vettore di input
    n = length(x);
    
    % Indici per i termini x_i e x_(i+1)
    i = (1:n-1)';
    j = i + 1;
    
    % Differenze ricorrenti
    diff1 = x(j) - x(i).^2;
    diff2 = 1 - x(i);
    
    % Calcolo del valore della funzione
    f = sum(100 * diff1.^2 + diff2.^2);
    
    % Calcolo del gradiente
    g = zeros(n, 1);
    g(i) = g(i) - 400 * diff1 .* x(i) - 2 * diff2;
    g(j) = g(j) + 200 * diff1;
    
    % Calcolo dell'Hessiano
    % Elementi diagonali principali
    diag_main = zeros(n, 1);
    diag_main(i) = diag_main(i) + 1200 * x(i).^2 - 400 * x(j) + 2;
    diag_main(j) = diag_main(j) + 200;
    
    % Elementi diagonali immediatamente superiori e inferiori
    diag_sub = -400 * x(i);
    
    % Creazione della matrice sparsa
    H = spdiags([[diag_sub; 0], diag_main, [0; diag_sub]], -1:1, n, n);
end