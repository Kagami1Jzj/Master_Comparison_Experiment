function X = QDNN(GT,Y,M,opts)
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
 U1 = quaternion(zerou1,U1i,U1j,U1k);
 zerou2 = zeros(n2,rank);
 V1i = randn(n2,rank);
 V1j = randn(n2,rank);
 V1k = randn(n2,rank);
 V1 = quaternion(zerou2,V1i,V1j,V1k);

U = U1;
V = V1;

X = U * V'; 
Z1 = quaternion(zeros(n1, rank),zeros(n1, rank),zeros(n1, rank),zeros(n1, rank));
Z2 = quaternion(zeros(n2,rank),zeros(n2,rank),zeros(n2,rank),zeros(n2,rank));
Z3 = quaternion(zeros(n1, n2),zeros(n1, n2),zeros(n1, n2),zeros(n1, n2));norm_two = norm(Y.*M, 'fro');

mu = 0.01;
rho = 1.03;  


for iter = 1 : numIter
  %% Update U and V

  U = (U1 - Z1 ./mu + (X + Z3 ./ mu) * V) * inv(eye(rank) + V' * V);
  V = (V1 - Z2 ./mu + (X + Z3 ./ mu)' * U) * inv(eye(rank) + U' * U)  ; 


  %% Update U1 and V1
  tempU = U + Z1./mu;
  tempV = V + Z2./mu;
  TH = lambda1 / (2 * mu); 
  [a1, b1, c1] = qsvd(tempU);
  b11 = max(diag(b1) - TH , 0);
  Qua_a1 = quaternion(a1(:,:,1),a1(:,:,2),a1(:,:,3),a1(:,:,4));
  Qua_c1 = quaternion(c1(:,:,1),c1(:,:,2),c1(:,:,3),c1(:,:,4));
  U1 = Qua_a1 * diag(b11) * Qua_c1';

  [a2, b2, c2] = qsvd(tempV);
  b22 = max(diag(b2) - TH , 0);
  Qua_a2 = quaternion(a2(:,:,1),a2(:,:,2),a2(:,:,3),a2(:,:,4));
  Qua_c2 = quaternion(c2(:,:,1),c2(:,:,2),c2(:,:,3),c2(:,:,4));
  V1 = Qua_a2 * diag(b22) * Qua_c2';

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
  loss_U = (norm((U - U1), 'fro') / norm((U1), 'fro'))^2;
  loss_V = (norm((V - V1), 'fro') / norm((V1), 'fro'))^2;
  loss_UV = (norm((temp - X), 'fro') / norm((temp), 'fro'))^2;
  if loss_U < tol && loss_V < tol && loss_UV < tol
     fprintf('Iter %d\n', iter);
    break;
  end    
end
end