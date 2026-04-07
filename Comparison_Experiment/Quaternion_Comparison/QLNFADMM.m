function [X] = QLNFADMM(GT,Y,M,opts)
q2double = @(X) double2q(X,'inverse');


lambda1 = opts.lambda1;
p = opts.p;
varepsilon = opts.varepsilon;
c = opts.c; 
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
V = V1;
X = U1 * V1'; 
[uu1,s1,vv1] = qsvd(U1); 
W_u = diag(s1);

[uu2,s2,vv2] = qsvd(V1); 
W_v = diag(s2);

Z1 = quaternion(zeros(n1, rank),zeros(n1, rank),zeros(n1, rank),zeros(n1, rank));
Z2 = quaternion(zeros(n2,rank),zeros(n2,rank),zeros(n2,rank),zeros(n2,rank));
Z3 = quaternion(zeros(n1, n2),zeros(n1, n2),zeros(n1, n2),zeros(n1, n2));

mu = 0.001;
rho = 1.1;  


for iter = 1 : numIter
  %% Update U and V
  U = (U1 - Z1 ./mu + (X + Z3 ./ mu) * V) * inv(eye(rank) + V' * V);
  V = (V1 - Z2 ./mu + (X + Z3 ./ mu)' * U) * inv(eye(rank) + U' * U)  ; 

  %% Update U1 and V1
  tempU = U + Z1 ./ mu;
  U1 = proximal_logQ(tempU,lambda1./(2 * mu),5);
tempV = V + Z2 ./ mu;
  V1 = proximal_logQ(tempV,lambda1./(2 * mu),5);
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

  % Stop if the termination condition is met
  loss_U = (norm((U - U1), 'fro') / norm((U1), 'fro'))^2;
  loss_V = (norm((V - V1), 'fro') / norm((V1), 'fro'))^2;
  loss_UV = (norm((temp - X), 'fro') / norm((temp), 'fro'))^2;
  if loss_U < tol && loss_V < tol && loss_UV < tol
     fprintf('Iter %d\n', iter);
    break;
  end    
end
end