clear
A0 = 1;%GV/m
N = 256;
Nz = 1024;
D = 100;%um
R = 10;%um
lambda = 0.5;%um;
k0 = 2*pi/lambda;%um^-1
gamma = 1,7E-5;
gamma=0;%所以是线性情况！！！（为了演示方便）
L=100;%um
dx = D/(N-1);
dy = D/(N-1);
dz = L/(Nz-1);
x = -D/2:dx:D/2;
xscreen = x;
y = -D/2:dy:D/2;
z = 0:dz:L;
t = 50;%fs
fprintf('Число Френеля %.2f\n',R^2/(L*lambda))

[X,Z] = meshgrid(x,z);
A = zeros(Nz,N,N);
dA = zeros(N,N);
k1 = zeros(N,N);
k2 = zeros(N,N);
k3 = zeros(N,N);
k4 = zeros(N,N);
kerr = zeros(N,N);

kx = 2*pi*[-N/2:N/2-1]/(N*dx);
kx = fftshift(kx);
ky = 2*pi*[-N/2:N/2-1]/(N*dy);
ky = fftshift(ky);
[kxg, kyg] = meshgrid(kx,ky);

for i = 1:N
    for j=1:N
        A(1,i,j) = A0*exp(-(x(i)^2+y(j)^2)/R^2);
    end
end
% for i = 1:N
%     for j=1:N
%         if (abs(x(i)^2+y(j)^2)<R^2)
%             A(1,i,j) = A0;
%         end
%     end
% end

timeVal0 = tic;
ftA = fft2(squeeze(A(1,:,:)));
temp = zeros(N,N);
kz = zeros(N,N);
for i = 1:(Nz-1)
    %Метод Эйлера
    % timerVal = tic;
    % A_freq = fft2(squeeze(A(i,:,:)));
    % kerr = fft2(squeeze(abs(A(i,:,:)).^2.*A(i,:,:)));
    % for j=1:N
    %     for k=1:N
    %         k1(j,k) =1i * (gamma*kerr(j,k)-A_freq(j,k)*(kx(j)^2+ky(k)^2))/(2*k0);
    %         dA(j,k) = k1(j,k)*dz;
    %     end
    % end
    % 
    % A(i+1,:,:) = reshape(ifft2(A_freq+dA),[1,N,N]);

    %Метод Рунгге-Кутты
    timerVal = tic;
    A_current = squeeze(A(i,:,:));
    A_freq = fft2(A_current);
    
    kerr = fft2(abs(A_current).^2 .* A_current);
    for j=1:N
        for k=1:N
            k1(j,k) = 1i * (gamma*kerr(j,k) - A_freq(j,k)*(kx(j)^2+ky(k)^2))/(2*k0);
        end
    end
    
    A_temp_freq = A_freq + 0.5*dz*k1;
    A_temp = ifft2(A_temp_freq);
    kerr2 = fft2(abs(A_temp).^2 .* A_temp);
    for j=1:N
        for k=1:N
            k2(j,k) = 1i * (gamma*kerr2(j,k) - A_temp_freq(j,k)*(kx(j)^2+ky(k)^2))/(2*k0);
        end
    end
    
    A_temp_freq = A_freq + 0.5*dz*k2;
    A_temp = ifft2(A_temp_freq);
    kerr3 = fft2(abs(A_temp).^2 .* A_temp);
    for j=1:N
        for k=1:N
            k3(j,k) = 1i * (gamma*kerr3(j,k) - A_temp_freq(j,k)*(kx(j)^2+ky(k)^2))/(2*k0);
        end
    end
    
    A_temp_freq = A_freq + dz*k3;
    A_temp = ifft2(A_temp_freq);
    kerr4 = fft2(abs(A_temp).^2 .* A_temp);
    for j=1:N
        for k=1:N
            k4(j,k) = 1i * (gamma*kerr4(j,k) - A_temp_freq(j,k)*(kx(j)^2+ky(k)^2))/(2*k0);
        end
    end
    
    dA = (dz/6) * (k1 + 2*k2 + 2*k3 + k4);
    A(i+1,:,:) = reshape(ifft2(A_freq + dA), [1,N,N]);
    fprintf('Выполнен %.2f %%，Время %.2f s\n',i/Nz*100,toc(timerVal))
end

fprintf('Сумма времени%.2f s\n',toc(timeVal0))


figure(1);
imagesc(x,z,abs(A(:,:,N/2)))
xlabel('x(μm)')
ylabel('z(μm)')
colorbar;
axis xy;

figure(2)
plot(x,abs(A(Nz,:,N/2)))
xlabel('x (um)');
ylabel('I');

figure(3)
imagesc(x,y,abs(squeeze(A(Nz,:,:))))
colorbar;
axis xy;

figure(4)
imagesc(x,y,abs(squeeze(A(1,:,:))))
colorbar;
axis xy;

figure(5)
plot(x,abs(A(1,:,N/2)))
xlabel('x (um)');
ylabel('I');

figure(6)
imagesc(x,z,angle(A(:,:,N/2)))
colorbar;
axis xy;

z_obs = L;
A_teor = zeros(Nz,N);
D_teor = zeros(Nz);

for i=1:Nz
    D_teor(i) = 2*z(i)/(k0*R^2);
    for j = 1:N
        D_para = D_teor(i);
        kPsi = x(j)^2/R^2 * D_para/(1+D_para^2) - atan(D_para);
        A_teor(i,j) = A0/sqrt(1+D_para^2)*exp(-(x(j)^2)/(R^2*(1+D_para^2)))*exp(1i*kPsi);
    end
end

figure(7)
plot(D_teor,abs(A(:,N/2,N/2)/A0))
hold on;
plot(D_teor,abs(A_teor(:,N/2)/A0));
xlabel('D')
ylabel('|A|/A0(units)')
title(['A0 - R = ', num2str(R), ' μm'])
hold off;

figure(8)
plot(x,abs(A(Nz,:,N/2)/A0))
hold on;
plot(x,abs(A_teor(Nz,:)/A0));
xlabel('r')
ylabel('|A|/A0(units)')
title(['A(r) - R = ', num2str(R), ' μm'])
hold off;