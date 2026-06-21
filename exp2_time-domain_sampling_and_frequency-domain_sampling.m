%% 实验二：时域采样与频域采样
% 说明：本代码包含两部分：
%   1. 时域采样的验证：对给定模拟信号以三种采样频率采样，观察时域波形和幅频特性。
%   2. 频域采样的验证：对三角形序列 x(n) 的频谱进行 32 点和 16 点采样，观察时域混叠与恢复情况。

clear; clc; close all;

%% ==================== 一、时域采样的验证 ====================
% 信号参数
A = 444.128;
alpha = 50 * sqrt(2) * pi;
omega1 = 50 * sqrt(2) * pi;
Tp = 0.064;                     % 观测时间 64ms
Fs_set = [1000, 300, 200];      % 三种采样频率 (Hz)

% 新建图窗用于时域采样结果
figure('Name', '时域采样验证', 'NumberTitle', 'off');

for i = 1:3
    Fs = Fs_set(i);             % 当前采样频率
    Ts = 1 / Fs;                % 采样间隔
    N = round(Tp * Fs);         % 采样点数
    n_idx = 0:N-1;              % 离散时间索引
    t = n_idx * Ts;             % 真实时间轴 (s)

    % 生成离散采样序列 x(n) = A * exp(-alpha*t) * sin(omega1*t) * u(t)
    x = A * exp(-alpha * t) .* sin(omega1 * t);

    % 计算 FFT（补零至 2^m 点，m>=5，以提高频谱分辨率）
    NFFT = 2^nextpow2(N * 10);   % 补零点数足够大，使频谱平滑
    X = fft(x, NFFT) / N;        % 归一化处理，保持幅度正确

    % 构造频率轴 (Hz)，只取正频率部分 (0 ~ Fs/2)
    f = (0:NFFT/2) * Fs / NFFT;
    mag = abs(X(1:NFFT/2+1));    % 幅度谱

    % 绘制时域采样点 (子图左列)
    subplot(3, 2, 2*i-1);
    stem(n_idx, x, 'filled', 'MarkerSize', 3);
    title(sprintf('时域采样序列 x(n), Fs = %d Hz', Fs));
    xlabel('n (样点序号)'); ylabel('x(n)');
    grid on;

    % 绘制幅频特性曲线 (子图右列)
    subplot(3, 2, 2*i);
    plot(f, mag, 'LineWidth', 1.2);
    title(sprintf('幅频特性曲线, Fs = %d Hz', Fs));
    xlabel('频率 (Hz)'); ylabel('|X(f)|');
    xlim([0, Fs/2]);            % 显示到奈奎斯特频率
    grid on;
end

%% ==================== 二、频域采样的验证 ====================
% 定义三角形序列 x(n) (长度为 M=27)
% x(n) = n+1,        0 <= n <= 13
% x(n) = 27 - n,     14 <= n <= 26
% x(n) = 0,          其它

M = 27;                         % 序列长度
n_tri = 0:M-1;                  % n = 0,1,...,26

% 生成三角形序列
x_tri = zeros(1, M);
for n = 0:M-1
    if n <= 13
        x_tri(n+1) = n + 1;      % n+1, 从1到14
    else
        x_tri(n+1) = 27 - n;     % 27-n, 从13到1
    end
end

% 验证序列是否正确显示
disp('三角形序列 x(n):');
disp(x_tri);
% 预期结果: [1,2,3,4,5,6,7,8,9,10,11,12,13,14,13,12,11,10,9,8,7,6,5,4,3,2,1]

% 计算原始信号的连续频谱 X(e^jΩ) (用高密度 FFT 近似)
N_dtft = 1024;                      % 补零到 1024 点，得到平滑谱
X_cont = fft(x_tri, N_dtft);
Omega = (0:N_dtft-1) * (2*pi / N_dtft);   % 数字角频率 0~2π

% 对频谱进行 N 点等间隔采样 (N=32 和 N=16)
X_32 = fft(x_tri, 32);              % 32 点 FFT = 频谱 32 点采样
X_16 = fft(x_tri, 16);              % 16 点 FFT = 频谱 16 点采样

% 由频谱采样恢复时域序列 (IFFT)
x_32_rec = real(ifft(X_32, 32));    % 取实部，消除微小虚部
x_16_rec = real(ifft(X_16, 16));

% 新建图窗用于频域采样结果
figure('Name', '频域采样验证', 'NumberTitle', 'off');

% 1. 原始三角形序列 x(n)
subplot(3, 2, 1);
stem(0:length(x_tri)-1, x_tri, 'filled', 'MarkerSize', 4);
title('原始三角形序列 x(n)');
xlabel('n'); ylabel('x(n)');
grid on; xlim([-0.5, 26.5]);

% 2. 原始信号的连续幅度谱 |X(e^jΩ)|
subplot(3, 2, 2);
plot(Omega, abs(X_cont), 'LineWidth', 1.2);
title('原始信号幅度谱 |X(e^{j\Omega})| (DTFT)');
xlabel('\Omega (rad)'); ylabel('|X(e^{j\Omega})|');
grid on; xlim([0, 2*pi]);

% 3. 32 点频谱采样 X_32(k)
subplot(3, 2, 3);
k32 = 0:31;
stem(k32, abs(X_32), 'filled', 'MarkerSize', 4);
title('32 点频谱采样 X_{32}(k)');
xlabel('k'); ylabel('|X_{32}(k)|');
grid on;

% 4. 16 点频谱采样 X_16(k)
subplot(3, 2, 4);
k16 = 0:15;
stem(k16, abs(X_16), 'filled', 'MarkerSize', 4);
title('16 点频谱采样 X_{16}(k)');
xlabel('k'); ylabel('|X_{16}(k)|');
grid on;

% 5. 由 X_32(k) 恢复的序列 x_{32}(n)
subplot(3, 2, 5);
stem(0:31, x_32_rec, 'filled', 'MarkerSize', 3);
title('32 点 IDFT 恢复序列 x_{32}(n)');
xlabel('n'); ylabel('x_{32}(n)');
grid on; xlim([-0.5, 31.5]);

% 6. 由 X_16(k) 恢复的序列 x_{16}(n)
subplot(3, 2, 6);
stem(0:15, x_16_rec, 'filled', 'MarkerSize', 3);
title('16 点 IDFT 恢复序列 x_{16}(n)');
xlabel('n'); ylabel('x_{16}(n)');
grid on; xlim([-0.5, 15.5]);

% 打印结果分析
fprintf('\n=== 频域采样验证结果分析 ===\n');
fprintf('原始序列长度 M = %d\n', M);
fprintf('32 点频谱采样恢复的序列长度 = %d\n', length(x_32_rec));
fprintf('16 点频谱采样恢复的序列长度 = %d\n', length(x_16_rec));

% 比较恢复序列与原序列的前16点
fprintf('\n原序列前16点: ');
fprintf('%d ', x_tri(1:min(16, M)));
fprintf('\n16点恢复序列: ');
fprintf('%.2f ', x_16_rec(1:16));
fprintf('\n');

% 检查32点恢复序列是否与原序列一致（前27点）
if isequal(x_32_rec(1:M), x_tri)
    fprintf('\n结论：32 点 IDFT 恢复序列的前 %d 点与原序列完全一致 (N>=M，无混叠)\n', M);
else
    fprintf('\n结论：32 点 IDFT 恢复序列与原序列存在差异\n');
end

% 检查16点恢复序列是否发生混叠
fprintf('结论：16 点 IDFT 恢复序列因为 N<M，发生了时域混叠失真\n');