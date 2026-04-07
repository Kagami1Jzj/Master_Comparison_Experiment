function [ X, T] = CNonLRMA(D,rho,T0,a,strname)
[U, S, V]   = svd(D,'econ');



for t = 1:350
   [X, T1] = DCInner(S,rho,T0,a,U,V,strname);
   err = sum((T1-T0).^2);
   if err < 1e-8 
       break
   end
   T0 = T1;
end
T = T1;
end

function [X,t] = DCInner(S,rho,J,epislon,U,V,strname)
lambda = 0.5/rho;
S0 = diag(S);
fun_sg = str2func( [ strname '_sg'] ) ;
grad   = fun_sg(J,epislon);
t = max(S0 - lambda * grad,0);
X = U *diag(t) * V';
end

