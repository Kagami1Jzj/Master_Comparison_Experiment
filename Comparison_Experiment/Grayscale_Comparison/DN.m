function [X] = DN(Y, M, opts)

tol = opts.tol;
[n1, n2] = size(Y);
lambda1 = 200;
omega = find(M);  
Yomega = Y(omega);
rank = 10;
numIter = opts.numIter;
%% Initialization
U1 = randn(n1, rank); 
V1 = randn(n2,rank); 
V = V1;
X = U1 * V1'; 
Z1 = zeros(n1, rank);
Z2 = zeros(n2,rank);
mu = 0.001;
rho = 1.1;  


for iter = 1 : numIter
  %% Update U and V
  U = (U1 - Z1 ./mu + (X + Z3 ./ mu) * V) * inv(eye(rank) + V' * V);
  V = (V1 - Z2 ./mu + (X + Z3 ./ mu)' * U) * inv(eye(rank) + U' * U)  ; 

  %% Update U1 and V1
 tempU = U + Z1./mu;
 tempV = V + Z2./mu;
 delta = lambda1 / (2 * mu);
 U1 = RealSVT(tempU,delta);
 V1 = RealSVT(tempV,delta);
 
  %% Update X
  temp = U * V';
  X = temp - Z3 ./ mu;
  tempc = (1 + mu);
  X(omega) = (mu .* temp(omega) - Z3(omega) + Yomega) ./ tempc;


  %% Update Lagrange multipliers
  Z1 = Z1 + mu .* (U - U1); 
  Z2 = Z2 + mu .* (V - V1); 
  Z3 = Z3 + mu .* (X - temp);   
  mu = mu * rho;


  %% Stop if the termination condition is met
  loss_U = (norm(U - U1, 'fro') / norm(U1, 'fro'))^2;
  loss_V = (norm(V - V1, 'fro') / norm(V1, 'fro'))^2;
  loss_UV = (norm(temp - X, 'fro') / norm(temp, 'fro'))^2;
  if loss_U < tol && loss_V < tol && loss_UV < tol
%     fprintf('Iter %d\n', iter);
    break;
  end    
end
end