function X = RealSVT(M,delta)
[U,S,V] = svd(full(M),'econ');
[n1,n2] = size(S);
temp = S - delta .* eye(n1);
Y = max(temp,0);
X = U * Y * V';