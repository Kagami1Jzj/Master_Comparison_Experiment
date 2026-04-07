function [X] = DeepQGeman(GT,Y, M,alpha)
q2double = @(X) double2q(X,'inverse');

mu = 0.001;
lamb = 1;
rho = 1.1;
[n1, n2] = size(Y);
sig = zeros(min(n1,n2),1);
gamma = 0.05;
strname = 'geman';

Yomega = Y(omega1);
numIter = 250;
tol = 0.001;

%% Initialization
X = Y;
Z = X;
V = q2double(X);
eta = quaternion(zeros(n1,n2),zeros(n1,n2),zeros(n1,n2),zeros(n1,n2));
eta2 = zeros(n1,n2,3);
for iter = 1 : numIter
  %% Update X
  QV = double2q(V);
  QZ = double2q(eta2);
  tempc = 1 + 2 * mu;
  X = (mu .* Z - eta + mu .* QV - QZ )./( 2 * mu);
  X(omega1) = (mu .* Z(omega1) - eta(omega1) + mu .* QV(omega1) - QZ(omega1) + Yomega) ./ tempc;
 
 

  %% Update Z
   tempA = X + eta./mu;
 [Z,~]  = CNonLRMA(tempA,mu/(2*lamb),sig,gamma,strname);

  %% Update V 
  TX = q2double(X);
tempV = TX + eta2 ./ mu;
V = FFDNet(tempV./255,sqrt(alpha./mu)./255).*255;

  %% Update Lagrange multipliers
  eta = eta + mu .* (X - Z);
  eta2 = eta2 + mu .* (TX - V);
  mu = mu * rho;
  %% Stop if the termination condition is met
  loss_X = (norm(X - Z, 'fro') / norm(Z, 'fro'))^2;
  loss_V = (norm(double2q(TX - V), 'fro') / norm(double2q(V), 'fro'))^2;
  if loss_X < tol && loss_V < tol
     fprintf('Iter %d\n', iter);
    break;
  end    
end
end