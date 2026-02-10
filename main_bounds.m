%% Initial data and generation of all possible combinations

warning off
nblocks = 5;  % Number of blocks of the linear system
if nblocks == 3
alphaVals = [0.1, 0.3, 0.9];
betaVals  = [1.2, 1.8, 5];
elseif nblocks == 4 | nblocks == 5
alphaVals = [0.1, 0.8];
betaVals  = [1.2, 2];
numRun = 10;
kgood = [];

n = round(50 + 20*rand(1,nblocks)); n = sort(n, 'descend')+[nblocks:-1:1];

%%
nAlpha = 1 + (nblocks - 1);  % alphaE + alphaR1,...,alphaR_{n-1}
nBeta  = 1 + (nblocks - 1);  % betaE + betaR1,...,betaR_{n-1}

ndgrid_inputs = [repmat({alphaVals}, 1, nAlpha), repmat({betaVals}, 1, nBeta)];
[ndgrid_outputs{1 : nAlpha + nBeta}] = ndgrid(ndgrid_inputs{:});
allComb = cell2mat(cellfun(@(x) x(:), ndgrid_outputs, 'UniformOutput', false));
clear ndgrid_outputs ndgrid_inputs

%% Bound and eigenvalue computation

numComb = size(allComb, 1);

% Loop over all possible combinations

itvec = [];
RedVec = [];
k= 0;
while k < numComb
    k = k+1;
    coeff = allComb(k,:);
    alphaE = [coeff(1) zeros(1, nblocks-1)]; betaE = [coeff(nAlpha+1) zeros(1, nblocks-1)];
    alphaR = coeff(2:nAlpha); betaR = coeff(nAlpha+2:end);

    if nblocks == 3
    bound_target =  FindBounds_3(alphaE,betaE,alphaR,betaR,nblocks);
    elseif nblocks == 4
    bound_target =  FindBounds_4(alphaE,betaE,alphaR,betaR,nblocks);
    elseif nblocks == 5
    bound_target =  FindBounds_5(alphaE,betaE,alphaR,betaR,nblocks);
    end

    bound(k,:) = bound_target;
    
    eigVals_pos_max = nan(numRun,1);
    eigVals_pos_min = nan(numRun,1);
    eigVals_neg_max = nan(numRun,1);
    eigVals_neg_min = nan(numRun,1);
    b = [eigVals_neg_min eigVals_neg_max eigVals_pos_min eigVals_pos_max];

    IT = 0;
    kk = 0;
    while kk < numRun
        kk = kk +1; 
        B = cell(1, nblocks-1);
        S = cell(1, nblocks);
        T = cell(1, nblocks);

        % generation of matrix E
        A0 = randn(n(1), n(1));
        [A0, S{1}] = matrix_generator1(A0, n(1), alphaE(1), betaE(1));
	T{1} = S{1};

        % generation of matrices B
        for i = 1:nblocks-1
            B{i} = rand(n(i+1), n(i));
            [S{i+1},err]  = matrix_generator2(B{i}, S{i}, n(i+1), alphaR(i), betaR(i));
	    if mod(i,2) == 1
		    T{i+1} = -S{i+1};
	    else
		    T{i+1} = S{i+1};
	    end
        end

	if err == 0
        [A, P] = matrix_construction(A0, B, S, T, n, nblocks);
	Q = inv(P)*A;

        eigVals = eig(Q);
        eig_pos = eigVals(eigVals > 0); eig_neg = eigVals(eigVals < 0);

        eigVals_pos_max(kk) = max(eig_pos);
        eigVals_pos_min(kk) = min(eig_pos);
        eigVals_neg_max(kk) = max(eig_neg);
        eigVals_neg_min(kk) = min(eig_neg);
	end

    end
    lambda(k,1) = min(eigVals_neg_min); lambda(k,2) = max(eigVals_neg_max);
    lambda(k,3) = min(eigVals_pos_min); lambda(k,4) = max(eigVals_pos_max);
    l = lambda(k,:);
    b = bound(k,:);
    bad = interlace(b,l);
    if bad == 0
	    kgood = [kgood k];
    end
    end

%end

bound = bound(kgood,:);
lambda = lambda(kgood,:);
%% Plot the results 
numComb = length(kgood);
lambda_sorted = zeros(numComb,4);

[bound, idx] = sort(bound,1);

for i = 1:size(bound,2)
    lambda_sorted(:,i) = lambda(idx(:,i), i);
end

figure('Position',[10, 10, 1000, 1000]);

subplot(2,2,1);
semilogy(1:numComb, bound(:,1), 'r', 'LineWidth', 2)
hold on 
semilogy(1:numComb, lambda_sorted(:,1),'b.', 'Markersize', 10)
hold off
xlim([1 numComb]);
title('Lower bounds negative eigenvalues', 'FontSize', 20);
ax1 = gca; ax1.FontSize = 16;

subplot(2,2,2);
semilogy(1:numComb, bound(:,2), 'r', 'LineWidth', 2)
hold on 
semilogy(1:numComb, lambda_sorted(:,2),'b.', 'Markersize', 10)
hold off
xlim([1 numComb]);
title('Upper bounds negative eigenvalues', 'FontSize', 20);
ax2 = gca; ax2.FontSize = 16;

subplot(2,2,3);
semilogy(1:numComb, bound(:,3), 'r', 'LineWidth', 2)
hold on 
semilogy(1:numComb, lambda_sorted(:,3),'b.', 'Markersize', 10)
hold off
xlim([1 numComb]);
title('Lower bounds positive eigenvalues', 'FontSize', 20);
ax3 = gca; ax3.FontSize = 16;

subplot(2,2,4);
semilogy(1:numComb, bound(:,4), 'r', 'LineWidth', 2)
hold on 
semilogy(1:numComb, lambda_sorted(:,4),'b.', 'Markersize', 10)
hold off
xlim([1 numComb]);
title('Upper bounds positive eigenvalues', 'FontSize', 20);
ax4 = gca; ax4.FontSize = 16;


clear ax1 ax2 ax3 ax4;
else
	fprintf('     WRONG NUMBER OF BLOCKS\n     PROGRAM WILL STOP\n')
end
