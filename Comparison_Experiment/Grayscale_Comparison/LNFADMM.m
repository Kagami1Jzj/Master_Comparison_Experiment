function [X] = LNFADMM(Y,M)

lambda1 = 30000;  
tol = 1e-3;
[n1, n2] = size(Y);

omega = find(M);  %发现M上的非零元素，并返回按列对索引向量。
Yomega = Y(omega);
numIter = 500; 
mu = 0.001;
rho = 1.1; 

%% Initialization
X = Y;
Z = X;
eta = zeros(n1,n2);

for iter = 1 : numIter
%%%%%%%%%%%%%%%%%%%%
  tempc = 1 + mu;
  X = Z - eta./mu;
   X(omega) = (mu .* Z(omega) - eta(omega) + Yomega) ./ tempc;
%%%%%%%%%%%%%%%%%%%%
   tempA = X + eta./mu;
 tempC  =  lambda1 ./ mu; %WNNM
  [tempA]  = proximal_logQ(tempA , tempC , 2000);
Z = tempA;



  %% Update Lagrange multipliers
  eta = eta + mu .* (X - Z);
  mu = mu * rho;
  %% Stop if the termination condition is met
  loss_X = (norm(X - Z, 'fro') / norm(Z, 'fro'))^2;
 imshow(uint8(Z));
  if loss_X < tol
%     fprintf('Iter %d\n', iter);
    break;
  end    
end
end