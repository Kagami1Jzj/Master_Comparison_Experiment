function [X] = NMF(Y, M)

lamb = 200;
mu = 0.001;
rho = 1.1;
[n1, n2] = size(Y);

omega = find(M);  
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
  tempC  =  lamb*10*2*sqrt(2) * sqrt(min(n1, n2)) / mu; 
  Z  = ComplexNMF(tempA,5,tempC);


 
  %% Update Lagrange multipliers
  eta = eta + mu .* (X - Z);
  mu = mu * rho;
  %% Stop if the termination condition is met
  loss_X = (norm(X - Z, 'fro') / norm(Z, 'fro'))^2;
 
  if loss_X < tol
%     fprintf('Iter %d\n', iter);
    break;
  end    
end
end