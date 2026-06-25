clc
clear all
close all

% addpath(genpath('..\LBFGS\Matlab')); %用于调用其它文件夹下的函数，例如lbfgsb.m
% addpath(genpath('..\ACQUIRE'));
% addpath(genpath('..\fminlbfgs'));
% addpath(genpath('..\Fista_LBFGS\lbfgs'));
% % 
% % II_sam = imread('D:\YE\xwechat_files\supermanyhb_84e9\msg\file\2025-07\0811\0.7\inter8.bmp');
% % II_back = imread('D:\YE\xwechat_files\supermanyhb_84e9\msg\file\2025-07\0811\0.7\back8.bmp');
% II_sam = imread('D:\YE\xwechat_files\supermanyhb_84e9\msg\file\2025-06\Test聚苯乙烯微球\2.bmp');
% II_back = imread('D:\YE\xwechat_files\supermanyhb_84e9\msg\file\2025-06\Test聚苯乙烯微球\2b.bmp');
% % II_sam = imread('E:\Halo_Correction\images\2022-08-03_19_38_02_181_minNA_allview_40x0.65_qingguangyan0.6_gra10u_15x2_200u_29vs58uw_ept30000_inter2.bmp');
% % II_back = imread('E:\Halo_Correction\images\2022-08-03_19_38_02_181_minNA_allview_40x0.65_qingguangyan0.6_gra10u_15x2_200u_29vs58uw_ept30000_back2.bmp');
% [phs1,ah1] = PUNF_pro(II_sam);
% [phs2,ah2]  = PUNF_pro(II_back);   
% phs_last = phs1 - phs2;%计算相位
% ah = ah1./ah2;%计算振幅
% % figure,mesh(II_sam),colormap(jet)
% % figure,imshow(II_back,[]),colormap(jet)
% % figure,imshow(ah,[])
% axis = 128;
% 
% %使用LBFGS算法进行光晕校正(针对相位)
% %截取所需的相位图
% x0 = 1267;%裁剪位置的中心坐标1132 561
% y0 = 1184;
% Nx = 256;%裁剪的宽度
% Ny = 256;
% phs_crop = imcrop(II_sam,[x0-Nx/2 y0-Ny/2 Nx-1 Ny-1]);
% figure,imshow(phs_crop),figure,colorbar;

% for index = 200:449
% index = 200;
% filename = ['D:\YE\xwechat_files\supermanyhb_84e9\msg\file\2025-07\0811\0.7\singlePhase\' num2str(index) '.h5'];
phs_load = double(h5read("pmma_dataset0812.h5",'/phi3_slices'));
phi3 = double(h5read("pmma0923.h5",'/phi3_slices'));
% true = double(h5read("pmma_t.h5",'/phi3_slices'));
% for idx = 1:250
% phs_true = true(:,:,10);
phs_load = phs_load(:,:,1);
% load = phs_crop;
% phs_crop = double(h5read(filename,'/Dataset1'));
% load = (load + rot90(rot90(load)))/2;
% load = (load + rot90(load) + rot90(rot90(load)) + rot90(rot90(rot90(load))) )/4;
figure,imshow(phs_load,[]);
% figure,mesh(phs_load, 'EdgeColor', 'none'); % 隐藏边缘线
% shading interp;                      % 平滑颜色插值
% colorbar;                            % 颜色条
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
x = (0:Nx-1)*dpix_m - (Nx-1)/2*dpix_m;  % 中心对称x坐标
y = (0:Ny-1)*dpix_m - (Ny-1)/2*dpix_m;  % 中心对称y坐标
[X, Y] = meshgrid(x, y);               % 生成二维网格
rhoxy = sqrt(X.^2 + Y.^2);  

theta = [0,45,90,135];
phs_new = Hilbert_phase(phi3,u,v,Lc,theta);

% figure,imshow(phs_new,[]),colormap(jet)
%设置迭代算法所需的参数
%系统参数
NAc = 0.095;%pmma = 0.095
% NAc = 0.061;%redcell = 0.051
NAf = 0.0072;%0th滤波器的直径为200um，对应的数值孔径为0.0072
% [kx,ky] = meshgrid(u,v);
[kx,ky] = meshgrid(2*pi*u,2*pi*v);
rho = sqrt(kx.^2+ky.^2);
% nr = 1.33; n0 = 1;
n0 = 1;
lambda = 0.574;beta0 = 2*pi/lambda;
% sigma_s = NAc*beta0;
sigma_s = NAc*beta0;
v = (2 * pi / lambda) * NAc * rhoxy; % 范西特-泽尼克定理自变量
% source = 2 * besselj(1, v) ./ v; % 互相干函数 μ(Δr)
% source(rhoxy == 0) = 1;
% source_f = fftshift(fft2(source));
source_f = exp(-rho.^2/2/sigma_s^2);
source = fftshift(ifft2(ifftshift((source_f))));
cutoff_freq = NAf*n0*beta0; % 物理截止频率(1/μm)
zero_f = double(rho <= cutoff_freq); % 硬截止
zero = fftshift(ifft2(ifftshift(zero_f)));
hi = (conj(source) .* zero);
% hi = hi / max(abs(hi(:)));
H = fftshift(fft2(hi));
% x = (0:length(u)-1) - floor(length(u)/2);
% x = x / (length(u) * max(abs(u)));
% 
% % 提取切片
% kx_slice = source_f(floor(size(source_f,1)/2)+1, :);
% kx_axis = kx(floor(size(kx,1)/2)+1, :);
% autocorr_slice = hi(floor(size(hi,1)/2)+1, :);
% 
% % 绘制频域 kx 切片
% figure;
% plot(kx_axis, kx_slice, 'b', 'LineWidth', 1.5);
% title('1D Slice (Fourier Plane)');
% xlabel('kx');
% ylabel('Amplitude');
% grid on;
% 
% % 绘制自相关函数切片并测量 \( \rho_c \)
% figure;
% plot(x, autocorr_slice, 'r', 'LineWidth', 1.5);
% title('1D Autocorrelation Function Slice');
% xlabel('x');
% ylabel('Normalized Amplitude');
% grid on;
% hold on;
% [~, peak_idx] = max(autocorr_slice);
% threshold = 1e-3;
% zero_idx = find(autocorr_slice(peak_idx:end) < threshold, 1) + peak_idx - 1;
% rho_c = x(zero_idx) - x(peak_idx);
% phs_load = (6)*phs_new/max(abs(phs_new(:)));
% phs_load = unwrap(phs_load);
phs_new = (5.13)*phs_new/max(abs(phs_new(:)));
% phs_new = unwrap(phs_new);
% phs_range = max(abs(phs_load(:)));
% phs_load = phs_load/max(abs(phs_load(:)));
phs_new = imgaussfilt(phs_new, 8, 'FilterSize', [31,31]);  % 自动归一化
cross = fftshift(fft2(exp(1i*phs_new))).* H;
phihalo = unwrap(fftshift(angle(ifft2(ifftshift(cross)))));

phim = phs_new - phihalo;
% phs_load = phs_load * phs_range;
% phim = phim * phs_range;
figure; 
plot(phs_load(axis,:)); hold on; 
plot(phs_new(axis,:));
% plot(phihalo(axis,:)); 
plot(phim(axis,:)); 
% plot(phi3(axis,:)); 
% figure,imshow(phim,[]),colormap(jet)
% % 
U3 = fftshift(fft2(exp(1i*phs_load)));
U0 = U3 ./ (1 - H);
phs0 = unwrap((angle(ifft2(ifftshift(U0)))));

% figure,imshow(phs0,[]),colormap(jet);

alpha = 0.01;%0.01/0.05
phi_m = phs_load;
% phi_initial = phs_load;
phi_initial = zeros(Nx,Ny);

fun = @(phi) myfun3_X(phi, phi_m, hi, alpha, Nx, Ny);
lb = zeros(size(phi_m(:))); % 非负约束
ub = inf(size(phi_m(:)));  % 无上界约束

% L-BFGS-B选项
opts = struct();
opts.maxIts = 50;       % 最大迭代次数
opts.factr = 1e7;       % 收敛阈值
opts.pgtol = 1e-8;       % 梯度阈值
opts.m = 20;             % L-BFGS内存大小
opts.printEvery = 25;     % 打印频率
% % opts.x0 = phs_load(:);

% 调用L-BFGS-B
[phi_opt, ~, info] = lbfgsb(fun, lb, ub, opts);

% 重塑结果
phi_initial = reshape(phi_opt, Nx, Ny);
% 
% % % 初始创建文件（仅在第一次运行时需要）
% if ~exist('pmma0923.h5', 'file')
%     h5create('pmma0923.h5', '/phi3_slices', [256, 256, Inf], ...
%              'Datatype', 'double', 'ChunkSize', [256, 256, 1]);
%     h5create('pmma0923gt.h5', '/phi3_slices', [256, 256, Inf], ...
%              'Datatype', 'double', 'ChunkSize', [256, 256, 1]);
% end
% % 
% % % 获取当前数据集大小
% infom = h5info('pmma0923.h5', '/phi3_slices');
% currentSize = infom.Dataspace.Size;
% % 
% % % 确定要写入的位置（追加到第三维）
% n = currentSize(3) + 1;  % 新数据的位置
% % 
% % % 写入新数据
% h5write('pmma0923.h5', '/phi3_slices', phi_m, [1,1,n], [256, 256,1]);
% h5write('pmma0923gt.h5', '/phi3_slices', phi_initial, [1,1,n], [256, 256,1]);
% % % % disp(idx);
% 
% 
% % end
% phi_true = phi_initial;
% phi_halo = phi_initial - phi_m;
% % % 应用动态范围匹配
% % [phi_initial,phi_halo] = match_dynamic_range(phi_initial,phi_halo ,phi_m);
% % phi_initial = phi_initial - min(phi_initial(:));
% figure,imshow(phi_m,[]),colormap(jet);
% figure,imshow(phi_initial,[]),colormap(jet);
% figure; 
% plot(phi_initial(axis,:)); hold on; 
% plot(phs_load(axis,:)); 
% plot(true(axis,:));
% 
% % cutoff_freq = 0.01*n0*beta0; % 物理截止频率(1/μm)
% % zero_f = double(rho <= cutoff_freq); % 硬截止
% % % zero_f = exp(-rho.^2/(2*sigma^2)); % 高斯型低通
% % H = source_f .* conj(zero_f);
% % hi = fftshift(real(ifft2(ifftshift(H))));
% % hi = hi / max(abs(hi(:)));
% % H = fftshift(fft2(hi));

U = exp(1i*phi_initial);
% cross = fftshift(fft2(U)).* fftshift(fft2(hi));
cross = fftshift(fft2(U)).* H;
U_halo = (ifft2(ifftshift(cross)));
phihalo = unwrap(fftshift(angle(U_halo)));
phim = phi_initial - phihalo;
figure,imshow(phi_initial,[]),colormap(jet);
figure; 
plot(phi_initial(axis,:)); hold on; 
% plot(phi_m(axis,:)); 
plot(phim(axis,:));
plot(phs_load(axis,:));
legend('iteration','forward','phi3');

% plot(phs_true(axis,:));
% legend('phi1-iter','phi3-iter','forward','phi1-true');
% figure,imshow(phi_m,[]),colormap(jet);figure,imshow(phim,[]),colormap(jet);
% figure; 
% plot(phi_m(axis,:)); hold on; 
% plot(phim(axis,:)); 
% legend('iter','forward');
% 动态范围匹配（论文2%-98%百分位匹配）
[phi_normalized,halo_normalized] = match_dynamic_range(phi_initial,phihalo,phs_load);
% phi_initial = phi_initial - min(phi_initial(:));
figure; 
plot(x,phi_normalized(axis,:)); hold on; 
% plot(halo_normalized(axis,:)); 
plot(x,phs_load(axis,:)); 

% figure,mesh(phi_normalized, 'EdgeColor', 'none'); % 隐藏边缘线
% shading interp;                      % 平滑颜色插值
% colorbar;                            % 颜色条
function [phi_normalized, y_normalized] = match_dynamic_range(phi, y,phi_ref)
    low_ref = prctile(phi_ref(:), 2);
    high_ref = prctile(phi_ref(:), 98);
    low = prctile(phi(:), 2);
    high = prctile(phi(:), 98);
    scale_factor = (high_ref - low_ref) / (high - low);
    phi_normalized = phi * scale_factor;
    y_normalized = y * scale_factor;
%     phi_normalized = phi_normalized - min(phi_normalized(:));
%     y_normalized = y_normalized - min(y_normalized(:));
%     phi_normalized = low_ref + scale_factor * (phi - low);
%     phi_normalized = max(phi_normalized, 0);
%     
end
function phs = unwrap(phase)
    a = phase;
    [M,N]=size(a);                                    %计算二维包裹相位的大小（行、列数）
    dx=zeros(M,N);dy=zeros(M,N);                      %预设包裹相位沿x方向和y方向的梯度
    m=1:M-1; 
    dx(m,:)=a(m+1,:)-a(m,:);                          %计算包裹相位沿x方向的梯度
    dx=dx-pi*round(dx/pi);                            %去除梯度中的跳跃
    n=1:N-1;
    dy(:,n)=a(:,n+1)-a(:,n);                          %计算包裹相位沿y方向的梯度
    dy=dy-pi*round(dy/pi);                            %去除梯度中的跳跃
    p=zeros(M,N);p1=zeros(M,N);p2=zeros(M,N); %为计算ρnm作准备
    m=2:M;
    p1(m,:)=dx(m,:)-dx(m-1,:);                        %计算Δgxnm-Δgx(n-1)m
    n=2:N;
    p2(:,n)=dy(:,n)-dy(:,n-1);                        %计算Δgynm–Δgyn(m-1)
    p=p1+p2;                                          %计算ρnm
    p(1,1)=dx(1,1)+dy(1,1);                           %计算ρnm
    n=2:N;
    p(1,n)=dx(1,n)+dy(1,n)-dy(1,n-1);                 %赋值Neumann边界条件
    m=2:M;
    p(m,1)=dx(m,1)-dx(m-1,1)+dy(m,1);
    pp=dct2(p)+eps;                                   %计算ρnm的DCT
    fi=zeros(M,N);
    for m=1:M                                         %计算Φnm在DCT域的精确解
       for n=1:N  
          fi(m,n)=pp(m,n)/(2*cos(pi*(m-1)/M)+2*cos(pi*(n-1)/N)-4+eps);
       end
    end
    fi(1,1)=pp(1,1);                                  %赋值DCT域的Φ11
    phs=idct2(fi); 
end
