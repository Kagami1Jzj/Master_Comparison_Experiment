GT = double(imread("1.png"));
Y = GT;
[n1,n2] = size(Y);
opts1.lambda1 = 8*sqrt(max(n1, n2));
opts1.varepsilon = 1e-8;
opts1.c = 1;
opts1.rank = 10;
opts1.p = 0.5;
opts1.numIter = 500;
opts1.tol = 1e-3;
alpha = 30;

[n1, n2] = size(GT);
M = zeros(n1, n2);

M1 = double(imread("75_masktest.png"));
M2 = M1(:,:,1);
omega1 = find(M2);
M(omega1) = 1; 

  imgN = zeros(n1,n2);
  imgN(omega1) = Y(omega1);

psnr1 = psnr(double(GT)./255, double(imgN)./255);
ssim1 = ssim(double(GT)./255, double(imgN)./255);

fprintf('PSNR is %2.2f dB\n', psnr1);
fprintf('SSIM is %2.4f dB\n', ssim1);
figure;



% X2 = RLMF(imgN, M, opts1);
% X2(omega1)  =imgN(omega1);
% psnr1 = psnr(X2./255,double(GT)./255);
% SSIM1 = ssim(double(GT)./255, X2./255);
% fprintf('PSNR achieved by RLMF is %2.2f dB\n', psnr1);
% fprintf('SSIM achieved by RLMF is %2.4f dB\n', SSIM1);

% X3 = DN(imgN, M, opts1);
% X3(omega1)  =imgN(omega1);
% psnr1 = psnr(X3./255,double(GT)./255);
% SSIM1 = ssim(double(GT)./255, X3./255);
% fprintf('PSNR achieved by DN is %2.2f dB\n', psnr1);
% fprintf('SSIM achieved by DN is %2.4f dB\n', SSIM1);
% 
% X4 = FN(imgN, M, opts1);
% X4(omega1)  =imgN(omega1);
% psnr1 = psnr(X4./255,double(GT)./255);
% SSIM1 = ssim(double(GT)./255, X4./255);
% fprintf('PSNR achieved by FN is %2.2f dB\n', psnr1);
% fprintf('SSIM achieved by FN is %2.4f dB\n', SSIM1);
% 
% X5 = Geman(imgN, M);
% X5(omega1)  =imgN(omega1);
% psnr1 = psnr(X5./255,double(GT)./255);
% SSIM1 = ssim(double(GT)./255, X5./255);
% fprintf('PSNR achieved by Geman is %2.2f dB\n', psnr1);
% fprintf('SSIM achieved by Geman is %2.4f dB\n', SSIM1);

% X6 = WNNM(imgN, M);
% X6(omega1)  =imgN(omega1);
% psnr1 = psnr(X6./255,double(GT)./255);
% SSIM1 = ssim(double(GT)./255, X6./255);
% fprintf('PSNR achieved by WNNM is %2.2f dB\n', psnr1);
% fprintf('SSIM achieved by WNNM is %2.4f dB\n', SSIM1);

% X7 = LNFADMM(imgN, M);
% X7(omega1)  =imgN(omega1);
% psnr1 = psnr(X7./255,double(GT)./255);
% SSIM1 = ssim(double(GT)./255, X7./255);
% fprintf('PSNR achieved by LNFADMM is %2.2f dB\n', psnr1);
% fprintf('SSIM achieved by LNFADMM is %2.4f dB\n', SSIM1);
% 
% X8 = NMF(imgN, M);
% X8(omega1)  =imgN(omega1);
% psnr1 = psnr(X8./255,double(GT)./255);
% SSIM1 = ssim(double(GT)./255, X8./255);
% fprintf('PSNR achieved by NMF is %2.2f dB\n', psnr1);
% fprintf('SSIM achieved by NMF is %2.4f dB\n', SSIM1);

