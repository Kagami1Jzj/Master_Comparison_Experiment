function  [X,svp]  = ComplexWNNM(D,mu)
[U, S, V]   = svd(D,'econ');


[SigmaZ, svp] = ClosedWNNM(diag(S), mu, eps);
 X            = U(:, 1:svp) * diag(SigmaZ) * V(:, 1:svp)';