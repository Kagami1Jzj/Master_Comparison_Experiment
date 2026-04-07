function X = QDFN(GT,Y,M,opts)
q2double = @(X) double2q(X,'inverse');


lambda1 = opts.lambda1;
tol = opts.tol;
[n1, n2] = size(Y);
omega = find(M); 
Yomega = Y(omega);

rank = opts.rank;
numIter = opts.numIter; 
%% Initialization
 zerou1 = ones(n1,rank);
 U1i = zeros(n1, rank);
 U1j = zeros(n1, rank);
 U1k = zeros(n1, rank);
 U = quaternion(zerou1,U1i,U1j,U1k);
 zerou2 = ones(n2,rank);
 V1i = zeros(n2,rank);
 V1j = zeros(n2,rank);
 V1k = zeros(n2,rank);
 V = quaternion(zerou2,V1i,V1j,V1k);

X = U * V'; 
Z = quaternion(zeros(n1, n2),zeros(n1, n2),zeros(n1, n2),zeros(n1, n2));
mu = 0.01;
rho = 1.03;  


for iter = 1 : numIter
  %% Update U and V
  U = (X + Z ./ mu) * V * inv(lambda1/mu .* eye(rank) + V' * V);
  V = (X + Z ./ mu)' * U * inv(lambda1/mu .* eye(rank) + U' * U)  ; 

 
  %% Update X
  temp = U * V';
  X = temp - Z ./ mu;
  tempc = (1 + mu);
 X(omega) = (mu .* temp(omega) - Z(omega) + Yomega) ./ tempc;

  %% Update Lagrange multipliers
  Z = Z + mu .* (X - temp);     
  mu = mu * rho;


  %% Stop if the termination condition is met
  loss_UV = (norm((temp - X), 'fro') / norm((temp), 'fro'))^2;
  if  loss_UV < tol
     fprintf('Iter %d\n', iter);
    break;
  end    

end
end