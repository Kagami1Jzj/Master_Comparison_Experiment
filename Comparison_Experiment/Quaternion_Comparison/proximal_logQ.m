function [X] = proximal_logQ(A,alpha,epsilon)
% The proximal operator of the matrix logarithmic norm, solving the following optimization problem:
% min_{X}  0.5*||X-A||_F^2 + alpha*||X||_L^1
% ---------------------------------------------

 
[u,s1,v] = svd(A,'econ');
% size(u)
% size(v)
[m,n] = size(s1);
s2 = diag(s1);
s = zeros(size(s2));
s3 = s;
temp = s2 > (2 * sqrt(alpha) - epsilon);  % judge whether $\Delta$>0
s3 = s2(temp);
root = 0.5 .* (s3 - epsilon + sqrt((s3 + epsilon).^2 - 4 * alpha)); % the larger root of the quadratic equation
s(temp) = (root > 0 & root .* (0.5 * root - s3) + alpha * log(1 + root / epsilon)  <0) .* root; % determine non-zero singular values
[m1,n1]=size(diag(s));
s4 = zeros(m,n);
s4(1:m1,1:n1) = diag(s);
X = u * s4 * v';
end