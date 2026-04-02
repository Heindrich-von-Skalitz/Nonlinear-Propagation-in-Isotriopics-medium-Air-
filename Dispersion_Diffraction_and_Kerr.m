clear,clc,close all;
T=50;%fs 光束宽度
betta=0.05;%2β_2 色散系数
A0=100;
rho=10;%μm 光束宽度
zmax=100;%μm 传播距离。必须让dz<0.2λ-0.3λ
R=25;%μm 观测半径宽度
maxt=500;%fs 观测时间宽度

Nt=1024;%需要傅里叶变换，必须为2的幂指数
Nrho=1025;%不用傅里叶变换，最好为奇数以让中点为0
Nz=50000;%不用傅里叶变换
NzPlt=10;
Nsave=1000;%写入文件数，小于Nz

lambda=0.632;%μm 波长
k0=2*pi/lambda;
gamma=1E-5;%克尔效应系数
c=0.299792458;%μm/fs
omega0=k0*c;%fs^-1

dz=zmax/Nz;
drho=2*R/Nrho;
zlist=linspace(0,zmax,Nz);
zplot=linspace(0,zmax,NzPlt);
zsave=linspace(0,zmax,Nsave);
rholist=linspace(-R,R,Nrho);
taulist=linspace(-maxt,maxt,Nt);
dt = taulist(2) - taulist(1);
[rhoMesh,tauMesh]=meshgrid(rholist,taulist);

omega = (0:Nt-1) * (2*pi/(Nt*dt));      % 从 0 到 2π/dt - Δω
omega(omega > pi/dt) = omega(omega > pi/dt) - 2*pi/dt; % 将后半映射到负频率
omega=omega(:);

A=zeros(Nt,Nrho);
Ares=zeros(Nt,Nrho,NzPlt);
for i = 1:Nrho
    A(:,i)=A0*exp(-rholist(i)^2/rho^2)*exp(-taulist.^2./T^2);
end

figure;
hold on; grid on; box on;
contourf(rholist, taulist, A, 20, 'LineColor', 'none');
xlabel("ρ")
ylabel("τ")
colorbar;
colormap(jet);

if exist('propagationFemImpulse.mat', 'file')
    delete('propagationFemImpulse.mat');
end
m = matfile('propagationFemImpulse.mat', 'Writable', true);
m.("Nsave")=Nsave;

deltaplot=int16(Nz/NzPlt);
deltasave=max(1, floor(Nz / Nsave));
cntplot=0;
cntsave=0;
summ=zeros(1,Nz);
energ0=sum(abs(A),"all");
halfdz=dz/2;
total_start = tic;
for i = 1:Nz
    tic;
    Diffr=zeros(Nt,Nrho);
    if mod(i-1,deltaplot) == 0
        cntplot=1+cntplot;
        Ares(:,:,cntplot)=A;
    end
    if mod(i-1, deltasave) == 0
        cntsave = cntsave + 1;
        var_name = sprintf('A%d', cntsave);
        varz_name = sprintf('z%d', cntsave);
        m.(var_name) = A;
        m.(varz_name) = zlist(i);
    end
    A=ifft(fft(A,[],1).*exp((betta*1i*dz*0.5).*omega.^2),[],1);
    %欧拉法，极其不稳定，废除
    % for j = 2:(Nrho-1)
    %     for idx = 1:Nt
    %         Diffr(idx,j)=diffopr(A(idx,j-1),A(idx,j),A(idx,j+1),rholist(j),drho)*(1i*dz/(2*k0));
    %     end
    % end
    % Diffr(:,1)=4*(A(:,2)-A(:,1))/drho^2*(1i*dz/(2*k0));

    %非线性效应
    K1 = nonlinopr_fft(A,  gamma,omega0,omega);
    A_tmp = A + (dz/2) * K1;
    K2 = nonlinopr_fft(A_tmp,  gamma,omega0,omega);
    A_tmp = A + (dz/2) * K2;
    K3 = nonlinopr_fft(A_tmp, gamma,omega0,omega);
    A_tmp = A + dz * K3;
    K4 = nonlinopr_fft(A_tmp, gamma,omega0,omega);
    A = A + (dz/6) * (K1 + 2*K2 + 2*K3 + K4);
    
    

    % %解析解
    % A=A*exp(linopr(A, rholist, drho, k0)*halfdz);
    % A=A*exp(nonlinopr_fft(A, gamma,omega0,omega)*dz);
    % A=A*exp(linopr(A, rholist, drho, k0)*halfdz);

    %龙格库塔RK4，四倍运算量，千倍稳定性
    K1 = linopr(A, rholist, drho, k0);
    A_tmp = A + (dz/2) * K1;
    K2 = linopr(A_tmp, rholist, drho, k0);
    A_tmp = A + (dz/2) * K2;
    K3 = linopr(A_tmp, rholist, drho, k0);
    A_tmp = A + dz * K3;
    K4 = linopr(A_tmp, rholist, drho, k0);
    A = A + (dz/6) * (K1 + 2*K2 + 2*K3 + K4);

    A=ifft(fft(A,[],1).*exp((betta*1i*dz*0.5).*omega.^2),[],1);
    summ(i)=(sum(abs(A),"all")-energ0)/energ0;

    % if i == Nz/2%设计一个小孔
    %     idx_out = abs(rholist) > rho;
    %     A(:, idx_out) = 0;
    %     energ0=sum(abs(A),"all");
    % end
    stop1=toc;
    % tic
    fprintf("已完成: %.3f %%, 耗时: %.3f s\n", i/Nz*100,stop1);
    % stop2=toc;
    % fprintf("输出耗时: %.3f ms",stop2*1000);%输出耗时: 0.487 ms，可以认为不消耗任何时间
    if i == 1
        total_est = stop1 * Nz;  % 基于第一次迭代时间线性外推
        msgbox(sprintf('估算总时间: %.2f 秒 (%.2f 分钟)', total_est, total_est/60), '时间估算');
    end
end
total_time = toc(total_start);
fprintf('总运行时间: %.2f 秒 (%.2f 分钟)\n', total_time, total_time/60);

figure;
plot(zlist,summ)

figure;
m = 2;                     % 行数
n = ceil(NzPlt / m);       % 列数
tiledlayout(m, n, 'Padding', 'compact', 'TileSpacing', 'compact');

for i = 1:NzPlt
    nexttile;              % 定位到下一个子图位置
    hold on; grid on; box on;
    contourf(rholist, taulist, abs(Ares(:,:,i)), 20, 'LineColor', 'none');
    xlabel("ρ");
    ylabel("τ");
    colorbar;
    colormap(jet);
    title(sprintf("z = %.2f μm", zplot(i)));
end

figure;
m = 2;                     % 行数
n = ceil(NzPlt / m);       % 列数
tiledlayout(m, n, 'Padding', 'compact', 'TileSpacing', 'compact');

for i = 2:NzPlt
    nexttile;              % 定位到下一个子图位置
    hold on; grid on; box on;
    contourf(rholist, taulist, angle(Ares(:,:,i)), 20, 'LineColor', 'none');
    xlabel("ρ");
    ylabel("τ");
    colorbar;
    colormap(jet);
    title(sprintf("z = %.2f μm", zplot(i)));
end

% function out=diffopr(y_pre,y_now,y_next,x_now,dx)
%     if (y_next-y_now)/y_now >0.3
%         out=(1/abs(x_now))*(y_next-y_pre)/(2*dx) + (y_next-2*y_now+y_pre)/(dx^2);
%     else
%         out=(y_next-2*y_now+y_pre)/(dx^2);
%     end
% end

function L = linopr(A, rholist, drho, k0)
Nt = size(A,1);
Nrho = size(A,2);
L = zeros(Nt, Nrho);
for j = 2:Nrho-1
    if abs(rholist(j))>0
        L(:,j) = (1./rholist(j)).*(A(:,j+1)-A(:,j-1))/(2*drho) + (A(:,j+1)-2*A(:,j)+A(:,j-1))/drho^2;
    else
        L(:,j) = (A(:,j+1)-A(:,j-1))/(2*drho) + (A(:,j+1)-2*A(:,j)+A(:,j-1))/drho^2;
    end
end
L = L * (1i/(2*k0));
end

function L = nonlinopr(A, dtau, gamma,omega0)
Nt = size(A,1);
Nrho = size(A,2);
L=(abs(A).^2).*A*gamma*1i;
for j = 2:(Nt-1)
    L(j,:) = L(j,:) - gamma*(L(j+1,:)-L(j-1,:))/(2*dtau*omega0)/1i;
end
L(1,:) =zeros(1,Nrho);
L(Nt,:) = zeros(1,Nrho);
end

function L = nonlinopr_fft(A, gamma, omega0, omega)
% 使用预计算的频率向量
% A: 输入场 (Nt×Nrho)
% dt: 时间步长
% gamma: 非线性系数
% omega0: 中心频率
% omega: 频率向量 (Nt×1)
    N = (abs(A).^2) .* A;
    L0 = gamma * 1i * N;
    
    % 使用FFT计算导数
    N_fft = fft(N, [], 1);
    dN_dtau_fft = 1i * omega .* N_fft;  % ∂/∂τ → iω
    dN_dtau = ifft(dN_dtau_fft, [], 1);
    
    % 自陡峭项
    L_steep = -(gamma/omega0) * dN_dtau;
    
    % 总非线性项
    L = L0 + L_steep;
end