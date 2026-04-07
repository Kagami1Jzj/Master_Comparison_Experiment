function [X] = FN(Y, M, opts)

tol = opts.tol;
[n1, n2] = size(Y);
lambda1 = 200;
omega = find(M);  
Yomega = Y(omega);
rank = 10;
numIter = opts.numIter;
%% Initialization
U = randn(n1,rank);
V1 = randn(n2,rank); 
%%%%%%%%%%%%%%%%%%%%
%R = randn(N)   % 生成N×N个正态分布的随机数
%R = randn(M,N) % 生成M×N个正态分布的随机数
%%%%%%%%%%%%%%%%%%%%
V = V1;
X = U  *  V'; 

Z1 = zeros(n2, rank);
Z2 = zeros(n1, n2);
mu = 0.001;
rho = 1.1;  % this one can be tuned



for iter = 1 : numIter
  %% Update U and V
  U = ((mu .* X + Z2) * V) * inv(2 * lambda1 / 3 * eye(rank) + mu .* V' * V);
  V = (V1 - Z1 ./mu + (X + Z2 ./ mu)' * U) * inv(eye(rank) + U' * U)  ; 

  %% Update U1 and V1
 tempV = V + Z1./mu;
 delta = (2 * lambda1) / (3 * mu);
 V1 = RealSVT(tempV,delta);
 
  %% Update X
  temp = U * V';
  X = temp - Z2 ./ mu;
  tempc = (1 + mu);
  X(omega) = (mu .* temp(omega) - Z2(omega) + Yomega) ./ tempc;


  %% Update Lagrange multipliers
  Z1 = Z1 + mu .* (V - V1); 
  Z2 = Z2 + mu .* (X - temp);   
  mu = mu * rho;


  %% Stop if the termination condition is met
  loss_V = (norm(V - V1, 'fro') / norm(V1, 'fro'))^2;
  loss_UV = (norm(temp - X, 'fro') / norm(temp, 'fro'))^2;
  if loss_V < tol && loss_UV < tol
%     fprintf('Iter %d\n', iter);
    break;
  end    
end
end