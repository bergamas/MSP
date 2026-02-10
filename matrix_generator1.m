function [A, S] = matrix_generator1(A, n, alpha, beta)
%
% function [A, S] = matrix_generator1(A, n, alpha, beta)
%
% This function transform a random matrix A in an SPD matrix, then computes S
% such that E = S^(-1)*A has eigenvalues in [alpha, beta]

    A = (A + A')/2; min_eig = min(eig(A));
    A = A + 1.01 * abs(min_eig) * eye(n(1));
    
    lambda_max = max(eig(A));
    lambda_min = min(eig(A));
    
    x = ((1/beta)*lambda_max - (1/alpha)*lambda_min)/(lambda_max - lambda_min);
    y = (1/beta)*lambda_max - x * lambda_max;
    
    S = x * A + y * eye(n);

end
