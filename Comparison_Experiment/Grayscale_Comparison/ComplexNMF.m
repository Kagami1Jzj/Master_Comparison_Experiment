function  [X,svp]  = ComplexNMF(D,alpha,mu)
[U, S, V]   = svd(D,'econ');
[SigmaZ, svp] = ClosedNMF(diag(S),alpha, mu);
 X            = U(:, 1:svp) * diag(SigmaZ) * V(:, 1:svp)';