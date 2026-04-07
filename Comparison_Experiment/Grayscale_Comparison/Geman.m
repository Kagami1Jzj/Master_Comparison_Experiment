function [X] = Geman(Y, M)

mu = 0.001;
lamb = 5;
rho = 1.1;
[n1, n2] = size(Y);
sig = zeros(min(n1,n2),1);
gamma = 0.01;
strname = 'geman';

omega = find(M);  %发现M上的非零元素，并返回按列对索引向量。
Yomega = Y(omega);
numIter = 250;
tol = 0.001;

%% Initialization
X = Y;
Z = X;
eta = zeros(n1,n2);

for iter = 1 : numIter
  %% Update X
  tempc = 1 + mu;
  X = Z - eta./mu;
  X(omega) = (mu .* Z(omega) - eta(omega) + Yomega) ./ tempc;
 
 

  %% Update Z
   tempA = X + eta./mu;
 [Z,~]  = CNonLRMA(tempA,mu/(2*lamb),sig,gamma,strname);


  %% Update Lagrange multipliers
  eta = eta + mu .* (X - Z);
  mu = mu * rho;
X(omega) = Yomega;

  %% Stop if the termination condition is met
  loss_X = (norm(X - Z, 'fro') / norm(Z, 'fro'))^2;
 
  if loss_X < tol
     fprintf('Iter %d\n', iter);
    break;
  end    
end
end