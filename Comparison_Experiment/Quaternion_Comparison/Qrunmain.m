GT = double(imread("1.png"));
MR = 0.5;
q2double = @(X) double2q(X,'inverse');

strname = 'QWNNM';
% strname = 'Qlaplace';
% strname = 'Qgeman';
% strname = 'QLNF';
% strname = 'QDFN';
%  strname = 'QDNN';
% strname = 'QFNN';
% strname = 'Deepgeman';


GT = double(GT);  
Y = double2q(GT);
[n1, n2, n3] = size(GT);
rate = 0.15;    
M = zeros(n1, n2);  
omega = rand(n1 * n2 , 1) < rate;  
M(omega) = 1;
omega1 = find(M);

opts1.lambda1 = 8*sqrt(max(n1, n2));
opts1.varepsilon = 1e-8;
opts1.c = 1;
opts1.rank = 15;
opts1.p = 0.5;
opts1.numIter = 150;
opts1.tol = 1e-3;
alpha = 20;


  imgN = double2q(zeros(n1,n2,n3));
  imgN(omega1) = Y(omega1);
  
psnr1 = psnr(double(GT)./255, q2double(imgN)./255);
SSIM00 = ssim(double(GT)./255, q2double(imgN)./255);
fprintf('PSNR is %2.2f dB\n', psnr1);
fprintf('PSNR is %2.4f dB\n', SSIM00);

 switch strname
     case 'QWNNM'
          tic;
             X1 = QWNNM(imgN, M);
          time2 = toc;
             X1(omega1)  =imgN(omega1);
             X1 = q2double(X1);
         
     case 'Qlaplace'
          tic;
         X1 = QLaplace(imgN,M);
         time2 = toc;
         X1(omega1)  =imgN(omega1);
         X1 = q2double(X1);
         
     case 'Qgeman'
         tic;
         X1 = QGeman(imgN,M);
          time2 = toc;
         X1(omega1)  =imgN(omega1);
         X1 = q2double(X1);
     case 'Deepgeman'
         tic;
         X2 = DeepGeman(Y,imgN,M,alpha);
          time2 = toc;
         X1 = X2(1:n1,1:n2);
         X1(omega1)  =imgN(omega1);
         X1 = q2double(X1);
     case 'QLNF'
         tic;
         X1 = QLNFADMM(Y,imgN,M,opts1);
          time2 = toc;
         X1(omega1)  =imgN(omega1);
         X1 = q2double(X1);     
     case 'QDFN'
         tic;
         X1 = QDFN(Y,imgN,M,opts1);
          time2 = toc;
         X1(omega1)  =imgN(omega1);
         X1 = q2double(X1);
     case 'QDNN'
         tic;
         X1 = QDNN(Y,imgN,M,opts1);
          time2 = toc;
         X1(omega1)  =imgN(omega1);
         X1 = q2double(X1);
     case 'QFNN'
         tic;
         X1 = QFNN(Y,imgN,M,opts1);
          time2 = toc;
         X1(omega1)  =imgN(omega1);
         X1 = q2double(X1);
 end
 
psnr3 = psnr(X1./255,double(GT)./255);
SSIM2 = ssim(double(GT)./255, X1./255);
fprintf('PSNR is %2.2f dB\n', psnr3);
fprintf('SSIM is %2.4f dB\n', SSIM2);
