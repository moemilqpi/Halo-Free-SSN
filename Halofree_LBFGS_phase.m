clc
clear all
close all

addpath(genpath('..\LBFGS\Matlab')); %用于调用其它文件夹下的函数，例如lbfgsb.m
addpath(genpath('..\ACQUIRE'));
addpath(genpath('..\fminlbfgs'));
addpath(genpath('..\Fista_LBFGS\lbfgs'));


II_sam = imread('..\images\1.bmp');
II_back = imread('..\images\1b.bmp');
[phs1,ah1] = PUNF_pro(II_sam);
[phs2,ah2]  = PUNF_pro(II_back);   
phs_last = phs1 - phs2;%计算相位
ah = ah1./ah2;%计算振幅
figure,imshow(phs_last,[]),colormap(jet)
figure,imshow(ah,[])

%使用LBFGS算法进行光晕校正(针对相位)
%截取所需的相位图
x0 = 1643;%裁剪位置的中心坐标1132 561
y0 = 1667;
Nx = 256;%裁剪的宽度
Ny = 256;
phs_crop = imcrop(phs_last,[x0-128 y0-128 Nx-1 Ny-1]);
figure,imshow(phs_crop,[]),colormap(jet)
FT_phs = fftshift(fft2(phs_crop));
figure,imshow(log(abs(FT_phs)+1),[]),colormap(jet)


%设定滤波器的参数
Lc = 2;  %相干长度设置为2um
dpix_c = 2.5;%像元尺寸为2.5um
mag = 40;
dpix_m = dpix_c/mag;
umax = 1/2/dpix_m;
vmax = 1/2/dpix_m;
du = 1/dpix_m/Nx;
dv = 1/dpix_m/Ny;
u = [-umax:du:umax-du];
v = [-umax:dv:umax-dv];
theta = [0,45,90,135];

%计算Hilbert变换得到的校正相位，后续考虑用该相位作为迭代初始值
phs_new = Hilbert_phase(phs_crop,u,v,Lc,theta);
figure,imshow(phs_new,[]),colormap(jet)

%设置迭代算法所需的参数
%系统参数
NAc = 0.09;
NAf = 0.0072; %0th滤波器的直径为200um，对应的数值孔径为0.0072
% [kx,ky] = meshgrid(u,v);
[kx,ky] = meshgrid(2*pi*u,2*pi*v);
rho = sqrt(kx.^2+ky.^2);
nr = 1.33; n0 = 1;
lambda = 0.574;beta0 = 2*pi/lambda;
kpthresh = NAc/nr*beta0;
source_f = exp(-rho.^2/2/kpthresh^2);
zero_f = double(rho <= NAf/n0*beta0); %这里如果不乘2pi(指beta0中的2pi)的话，hf就只有1个像素了，那么0th就是完美滤波器了，但是这与事实不符
H = source_f.*zero_f;
% H = conv2(source_f,zero_f,'same');
hi = ifft2(ifftshift(H));
figure,imshow(fftshift(hi),[]),colormap(jet)
weighingcoef = sum(sum(hi)); %Normalize so that the filter has unit norm.
H = H/weighingcoef;
hi = fftshift(ifft2(ifftshift(H)));

% figure,imshow(source_f,[]),colormap(jet)
figure,imshow(H,[]),colormap(jet)
figure,imshow(hi,[]),colormap(jet)



% x = [1:512];
% plot(x,source_f)
% % h = fspecial('gaussian',25,4);
% A1 = phs_crop;
% 
% A2 = conv2(A1,hi,'same');
% figure,imshow(A2,[]),colormap(jet)
% FT_A1 = fftshift(fft2(A1));
% FT_new = FT_A1.*H;
% A1_new = ifft2(ifftshift(FT_new));
% figure,imshow(A1_new,[]),colormap(jet)


%迭代函数与参数
alpha = 1;%正则化项系数5e-2
SmoothParTV = 1e-2; %平滑TV函数的系数

%迭代格式
A = H;
B = phs_crop;
% phs_new = zeros(Nx,Ny);
%由于需要对目标函数求导，因此这里如果用空域来算fcn的话，后续就没法对fcn求导了，因此这里考虑用频域来算fcn
%计算正则化项，这里的正则化项取空域下的TV正则化项，因为正则化项的目的是为了平滑，但是一般平滑都是针对空域的，很少说针对频域的。
% fcn = @(x) norm(abs(ifft2(ifftshift(A.*fftshift(fft2(x))))) - B)^2 + alpha*myTV_kong(x,dpix_m,dpix_m);
%fcn = @(x) norm((A-1).* x + fftshift(fft2(phs_crop)))^2 + alpha * myTV_kong(abs(ifft2(ifftshift(x))),dpix_m,dpix_m);
% [f,x0,opts] = para_lbfgs(phs_crop,phs_new,hi,alpha,SmoothParTV);
% tic
% [x,out]    = mylbfgs(f,x0,opts);
% t           = toc;
% fprintf(1,'--- fista: [ITER; OBJ]: [%4i; %1.2e]; TIME: %2.2f sec\n',length(out.trace),out.trace(end),t);
% plot(1:length(out.trace),log10(out.trace),'LineWidth',1.2,'Color','r');
% phs_halofree = vec2array(x,Nx,Ny);
% figure,imshow(phs_halofree,[]),colormap(jet)

% options = struct('GradObj','on','Display','iter','LargeScale','off','HessUpdate','lbfgs','InitialHessType','identity','GoalsExactAchieve',0);
% x0 = phs_new(:);
% myfun3 = @(x) myfun2(B,x,Nx,Ny,hi,alpha,SmoothParTV);
% tic
% [x2,fval2,exitflag,output,grad] = fminlbfgs(myfun3,x0,options);
% toc
% x2 = vec2array(x2,Nx,Ny);
% figure,imshow(x2,[]),colormap(jet)

% fcn = @(x) fcn_obj2(B,x,Nx,Ny,hi,alpha,SmoothParTV);
% grad = @(x) fcn_gradient2(B,x,Nx,Ny,hi,alpha,SmoothParTV);
% x = [];
% time = [];
% l  = zeros(Nx*Ny,1);    % lower bound
% u  = inf(Nx*Ny,1);      % there is no upper bound
% tstart=tic;
% fun     = @(x)fminunc_wrapper( x, fcn,grad); 
% % Request very high accuracy for this test:
% opts    = struct( 'factr', 1e4, 'pgtol', 1e-8, 'm', 10,'x0',phs_crop(:));
% opts.printEvery     = 1;
% if Nx*Ny > 10000
%     opts.m  = 50;
% end
% % Run the algorithm:
% [xk, ~, info] = lbfgsb(fun, l, u, opts );
% t=toc(tstart)
% % Record results
% x.lbfgsb    = xk;
% time.lbfgsb = t;
% xk = vec2array(xk,Nx,Ny);
% figure,imshow(xk,[]),colormap(jet)


%交替优化算法，fcn_obj3和fcn_gradient3
x0 = phs_new;
x0 = exp(1i*x0);
G0 = conv2(exp(1i*phs_new),hi,'same');
iter = 20;
for i=1:iter
    fprintf('iteration = %4i\n',i);
    %先优化G
    options = struct('GradObj','on','Display','iter','LargeScale','off','HessUpdate','lbfgs','InitialHessType','identity','GoalsExactAchieve',0);
    myfun3 = @(x) myfun3_G(B,x0,x,Nx,Ny,hi,alpha,SmoothParTV);
    tic
    [g2,fval2,exitflag,output,grad] = fminlbfgs(myfun3,G0,options);
    toc
    G_new = vec2array(g2,Nx,Ny);
    %再优化T
    options = struct('GradObj','on','Display','iter','LargeScale','off','HessUpdate','lbfgs','InitialHessType','identity','GoalsExactAchieve',0);
    myfun3 = @(x) myfun3_T(B,x,G_new,Nx,Ny,hi,alpha,SmoothParTV);
    tic
    [x2,fval2,exitflag,output,grad] = fminlbfgs(myfun3,x0,options);
    toc
    x_new = vec2array(x2,Nx,Ny);
    x0 = x_new;
    G0 = G_new;
end
figure,imshow(angle(x0),[]),colormap(jet)











