function X = QFNN(GT,Y,M,opts)
q2double = @(X) double2q(X,'inverse');


lambda1 = opts.lambda1;
tol = opts.tol;
[n1, n2] = size(Y);
omega = find(M);  
Yomega = Y(omega);

rank = opts.rank;
numIter = opts.numIter; 
%% Initialization
 zerou1 = zeros(n1,rank);
 U1i = randn(n1, rank);
 U1j = randn(n1, rank);
 U1k = randn(n1, rank);
 U = quaternion(zerou1,U1i,U1j,U1k) ;
 zerou2 = zeros(n2,rank);
 V1i = randn(n2,rank);
 V1j = randn(n2,rank);
 V1k = randn(n2,rank);
 V = quaternion(zerou2,V1i,V1j,V1k) ;

V1 = V;
X = U * V'; 
Z1 = quaternion(zeros(n2,rank),zeros(n2,rank),zeros(n2,rank),zeros(n2,rank));
Z2 = quaternion(zeros(n1, n2),zeros(n1, n2),zeros(n1, n2),zeros(n1, n2));
mu = 0.001;
rho = 1.03;  


for iter = 1 : numIter
  %% Update U and V
  U = (X + Z2 ./ mu) * V * inv((2 * lambda1)/(3 * mu) .* eye(rank) + V' * V);
  V = (V1 - Z1 ./mu + (X + Z2 ./ mu)' * U) * inv(eye(rank) + U' * U)  ; 


  %% Update U1 and V1
  tempV = V + Z1./mu;
  TH = (2 * lambda1) / (3 * mu); 

  [a1, b1, c1] = qsvd(tempV);
  b11 = max(diag(b1) - TH , 0);
  Qua_a1 = quaternion(a1(:,:,1),a1(:,:,2),a1(:,:,3),a1(:,:,4));
  Qua_c1 = quaternion(c1(:,:,1),c1(:,:,2),c1(:,:,3),c1(:,:,4));
  V1 = Qua_a1 * diag(b11) * Qua_c1';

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
  loss_V = (norm((V - V1), 'fro') / norm((V1), 'fro'))^2;
  loss_UV = (norm((temp - X), 'fro') / norm((temp), 'fro'))^2;
  if loss_V < tol && loss_UV < tol
     fprintf('Iter %d\n', iter);
    break;
  end    
end
end