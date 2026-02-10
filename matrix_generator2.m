function [S,err] = matrix_generator2(B, S0, n, alpha, beta)
%
% function [A, S] = matrix_generator1(B, S0, n, alpha, beta)
%
% This function receive B as input, that is a random rectangular matrix.
% Then computes S such that the eigenvalues of RR^T = B * S0^(-1) * B^T are
% contained in [alpha, beta].
% Note that RR^T is at least semi-positive definite by construction.

    err = 0;
    M = B * inv(S0) * B';
    
    lambda_max = eigs(M,1,'lm');
    lambda_min = eigs(M,1,'sm');
    if lambda_min < 1e-4
	    lambda_min = 1e-4;
    end
    
    x = ((1/beta)*lambda_max - (1/alpha)*lambda_min)/(lambda_max - lambda_min);
    y = (1/beta)*lambda_max - x * lambda_max;
    
    S = x * M + y * eye(n);
    if 0
    [V,D] = eig(S);
    Sprec = V*inv(sqrt(D))*V'*M*V*inv(sqrt(D))*V';
    l0 = eigs(Sprec,1,'sm');
    l1 = eigs(Sprec,1,'lm','Tolerance',1e-3);
    v = [lambda_min lambda_max l0-alpha beta-l1];
    if max(v(3)/alpha,v(4)/beta) > 1e-2
      err = 1;
      fprintf('%6d %12.4e %12.4e %12.4e %12.4e %12.4e %12.4e \n',n,v(1:2), l0,alpha,l1,beta)
    end
    end
end
