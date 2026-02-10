function [A, P] = matrix_construction(A0, B, S, T, n, nblocks)

% Allocation of matrix A
N = sum(n); A = zeros(N, N);


idx = cumsum([1, n]);

for i = 1:nblocks-1
    % row and column index 
    row_idx = idx(i):idx(i+1)-1;
    col_idx = idx(i+1):idx(i+2)-1;

    if i == 1
        A(row_idx, row_idx) = A0;
    end
    
    A(col_idx, row_idx) = B{i};
    A(row_idx, col_idx) = B{i}';
end

PD = blkdiag(S{:});
P = blkdiag(T{:});
for i = 1:nblocks-1
    
    row_idx = idx(i):idx(i+1)-1;
    col_idx = idx(i+1):idx(i+2)-1;
%   P(col_idx, row_idx) = B{i};
    P(row_idx, col_idx) = B{i}';

end
P = P'*inv(PD)*P;
end
