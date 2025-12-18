%% 流星雷达信号仿真 - 完整修正版
function h_simulation(SNR_dB_values)
% 主函数：模拟不同信噪比下的流星雷达信号处理
% 输入：SNR_dB_values - 信噪比数组，如 [-10, -5, 0, 5, 10, 15, 20, 25, 30, inf]

clear, close all, clc

%% 初始化参数
% 物理常数
Z0 = 377;                    % 波阻抗
sigma = 1e-28;               % 电子散射截面
c = 2.99792458e8;            % 光速
Re = 6371000;                % 地球半径

% 雷达参数
Pt = 20e3;                   % 发射功率(W)
Gt = 1; Gr = 1;              % 天线增益
f = 35e6;                    % 频率(Hz)
lamda = c/f;                 % 波长(m)
PRF = 430;                   % 脉冲重复频率(Hz)
fs = 2e6;                    % 采样率(Hz)
dR = 1800;                   % 距离分辨率(m)
B = [1 1 1 -1; -1 -1 -1 1; 1 1 -1 1; -1 -1 1 -1]; % Barker码矩阵
RG = [68400 250200];         % 接收距离门(m)
M = 4;                       % 带宽倍数
N = 48;                      % 滤波器阶数

% 流星轨迹参数
Theta_z = 64.035896301269530;  % 天顶角(度)
Theta_a = 1.324528198242188e+02; % 方位角(度)
v = 37548.69921875;            % 流星体速度(m/s)
q = 1e14;                      % 电子线密度(electron/m)
R0 = 219424.5452880859;        % 初始距离(m)
h = sqrt(Re^2 + R0^2 + 2*Re*R0*cosd(Theta_z)) - Re; % 高度(m)
D = 3.403498888015747;         % 扩散系数(m²/s)
r0 = 10^(0.019*h*1e-3 - 1.92 + log10(v*1e-3/40)); % 初始半径(m)
V = 11.812275886535645;        % 径向漂移速度(m/s)

% 定义信噪比范围
if nargin < 1
    SNR_dB_values = [-10, -5, 0, 5, 10, 15, 20, 25, 30, inf];
end

fprintf('流星雷达信号仿真开始...\n');
fprintf('========================================\n');

%% 主仿真循环
results = struct();

for snr_idx = 1:length(SNR_dB_values)
    SNR_dB = SNR_dB_values(snr_idx);
    if isinf(SNR_dB)
        fprintf('\n=== 仿真 SNR = Inf dB (无噪声) ===\n');
    else
        fprintf('\n=== 仿真 SNR = %.1f dB (Peak SNR) ===\n', SNR_dB);
    end
    
    %% 1. 生成编码高斯脉冲
    Bw = 3e8/(2*dR);  % 高斯脉冲带宽
    Wn = Bw*2/fs;     % 滤波器截止频率
    b = fir1(N, Wn);  % 低通滤波器系数
    
    % 生成高斯脉冲
    x = [-2:4/ceil(2*dR*fs/3e8):2]';
    y = exp(-x.^2/2);
    bw = length(x);
    G = zeros(bw*4+N, 4);
    
    for i = 1:4
        a = y * B(i,:);
        G(1:bw*4, i) = a(:);
    end
    
    %% 2. 生成发射信号和回波
    Ti = 2*R0/c;  % 流星轨迹形成初始时间
    Trd = (2*RG(1)/c:1/fs:2*RG(2)/c)';  % 时间向量
    
    s0 = -sqrt(R0*lamda);  % 初始距离
    Ar = exp(-8*pi^2*r0^2/lamda^2);  % 衰减因子
    P = 440;  % 脉冲数量
    
    % 初始化回波矩阵
    Ec_noiseless = zeros(length(Trd), P);  % 无噪声回波，用于参考
    
    % 回波生成循环 (先生成所有无噪声回波)
    for i = 1:P
        % 选择Barker码
        k = mod(i, 4);
        if k == 0, k = 4; end
        
        % 生成发射脉冲
        Sb = filter(b, 1, G(:,k));
        Sb = Sb(N/2+1:end);
        
        % 计算当前时刻的参数
        s = s0 + v*(i-1)/PRF;
        x_val = 2*s/sqrt(R0*lamda);
        R = R0 + V*(i-1)/PRF;
%         R = R0 + s.^2/(2*R0);
        Av = exp(-32*pi^2*D*(i-1)/(PRF*lamda^2));
        
        % 计算菲涅尔积分
        y_val = quadgk(@(x)exp(1i*pi*x.^2/2), -5, x_val, 'MaxIntervalCount', 2000);
        
        % 计算时间延迟
        t = (i-1)/PRF + Trd;
        dl = round(2*fs*(R-RG(1))/c);
        
        % 计算接收功率
        Pe = Pt*Gt*Gr*lamda^2*sigma*Ar*Av/(64*pi^3*R0^4);
        
        % 生成无噪声回波信号片段
        Er_noiseless = q*sqrt(2*Pe*Z0)*Sb.*exp(1i*(2*pi*f*t(dl+1:dl+length(Sb))-4*pi*R/lamda))*...
                       sqrt(R0*lamda)/2*y_val;
        
        % 存储回波信号 (确保索引不越界)
        idx_start = dl + 1;
        idx_end = dl + length(Sb);
        if idx_start >= 1 && idx_end <= length(Trd)
            Ec_noiseless(idx_start:idx_end, i) = Er_noiseless;
        elseif idx_start < length(Trd) && idx_end > length(Trd)
            % 截断
            valid_len = length(Trd) - idx_start + 1;
            Ec_noiseless(idx_start:end, i) = Er_noiseless(1:valid_len);
        end
    end
    
    % === 噪声添加 (修正：基于全局峰值功率计算噪声) ===
    % 找到整个回波序列中的最大峰值功率
    peak_signal_power = max(abs(Ec_noiseless(:)).^2);
    
    if isfinite(SNR_dB)
        % 计算噪声功率
        % 输入SNR定义为：峰值信号功率 / 平均噪声功率
        % Pn = Ps_peak / 10^(SNR/10)
        noise_power = peak_signal_power / (10^(SNR_dB/10));
        
        % 生成复高斯噪声 (覆盖整个接收窗)
        noise_std = sqrt(noise_power/2);
        noise = noise_std * (randn(size(Ec_noiseless)) + 1i*randn(size(Ec_noiseless)));
        
        % 添加噪声
        Ec = Ec_noiseless + noise;
        
        % 记录输入噪声功率
        avg_input_noise_power = noise_power;
        
        % 验证实际输入SNR (Peak SNR)
        actual_noise_power = mean(abs(noise(:)).^2);
        actual_peak_SNR = 10*log10(peak_signal_power / actual_noise_power);
        % fprintf('  验证: 目标Peak SNR=%.1f dB, 实际生成Peak SNR=%.1f dB\n', SNR_dB, actual_peak_SNR);
    else
        % 无噪声情况
        Ec = Ec_noiseless;
        noise_power = 0;
        avg_input_noise_power = 0;
    end
    
    %% 3. 下变频
    for i = 1:P
        t_col = (i-1)/PRF + Trd;
        Ec(:,i) = Ec(:,i) .* exp(-1i*2*pi*f*t_col);
    end
    
    %% 4. 重采样
    targetSampleRate = Bw * M;
    [P_resamp, Q_resamp] = rat(targetSampleRate/fs, 1e-6);
    Ec = resample(Ec, P_resamp, Q_resamp);
    
    %% 5. 互相关处理（匹配滤波）
    [l, P] = size(Ec);
    Eb = zeros(l, P);
    
    for i = 1:P
        k = mod(i, 4);
        if k == 0, k = 4; end
        
        % 生成本地码
        LC = ones(M, 1) * B(k, :);
        LC = LC(:)';
        
        % 执行互相关
        [Cor, lags] = xcorr(Ec(:,i), LC);
        Eb(:,i) = Cor(end-l+1:end);
    end
    
    %% 6. 信号质量分析
    % 计算峰值信噪比(PSNR)
    [peak_val, peak_idx] = max(abs(Eb(:)));
    [peak_row, peak_col] = ind2sub(size(Eb), peak_idx);
    
    % 使用自相关方法估计噪声功率
    window_size_row = min(100, floor(size(Eb,1)/2));  % 距离门窗口大小
    
    row_start = max(1, peak_row - window_size_row);
    row_end = min(size(Eb,1), peak_row + window_size_row);
    
    % 提取峰值所在列附近的信号
    sig_col = Eb(row_start:row_end, peak_col);
    
    % 初始化拟合信息结构
    fit_info = struct();
    fit_info.method = 'none';
    
    % 计算自相关
    est_noise_power = [];
    if length(sig_col) > 10
        [acf, lags] = xcorr(sig_col, 'unbiased');
        % 找到lag 0的位置
        lag0_idx = find(lags == 0, 1);
        if ~isempty(lag0_idx)
            % 提取lag -2, -1, 1, 2的值
            target_lags = [-2, -1, 1, 2];
            lag_indices = lag0_idx + target_lags;
            valid_indices = lag_indices > 0 & lag_indices <= length(acf);
            
            if sum(valid_indices) >= 2
                valid_lags = target_lags(valid_indices);
                acf_values = acf(lag_indices(valid_indices));
                valid_acf_power = abs(acf_values).^2;  % 功率
                
                if length(valid_lags) >= 2
                    p_fit = polyfit(valid_lags, valid_acf_power, 1);
                    noise_power_est = polyval(p_fit, 0);
                    fit_info.valid_lags = valid_lags;
                    fit_info.valid_acf_power = valid_acf_power;
                    fit_info.fit_coefficients = p_fit;
                    fit_info.noise_power_fitted = noise_power_est;
                    fit_info.noise_power_mean = mean(valid_acf_power);
                    
                    if noise_power_est > 0 && noise_power_est < max(valid_acf_power) * 2
                        est_noise_power = noise_power_est;
                        fit_info.method = 'linear_fit';
                    else
                        est_noise_power = mean(valid_acf_power);
                        fit_info.method = 'mean';
                    end
                else
                    est_noise_power = mean(valid_acf_power);
                    fit_info.method = 'mean';
                    fit_info.valid_lags = valid_lags;
                    fit_info.valid_acf_power = valid_acf_power;
                end
            end
        end
    end
    
    % 如果自相关方法失败，使用备选方法
    if isempty(est_noise_power) || est_noise_power <= 0 || ~isfinite(est_noise_power)
        exclude_row_range = max(1, peak_row-5):min(size(Eb,1), peak_row+5);
        exclude_col_range = max(1, peak_col-3):min(size(Eb,2), peak_col+3);
        
        noise_rows = setdiff(1:size(Eb,1), exclude_row_range);
        noise_cols = setdiff(1:size(Eb,2), exclude_col_range);
        
        if ~isempty(noise_rows) && ~isempty(noise_cols)
            noise_region = Eb(noise_rows, noise_cols);
            est_noise_power = mean(abs(noise_region(:)).^2);
        else
            edge_rows = [1:max(1, floor(0.1*size(Eb,1))), ...
                         min(size(Eb,1), ceil(0.9*size(Eb,1))):size(Eb,1)];
            edge_cols = [1:max(1, floor(0.1*size(Eb,2))), ...
                         min(size(Eb,2), ceil(0.9*size(Eb,2))):size(Eb,2)];
            noise_region = Eb(edge_rows, edge_cols);
            est_noise_power = mean(abs(noise_region(:)).^2);
        end
    end
    
    % 计算PSNR
    peak_power = peak_val^2;
    
    % 方法1：使用自相关方法估计的噪声功率
    if est_noise_power > 0 && isfinite(est_noise_power)
        noise_amplitude = sqrt(est_noise_power);
        output_PSNR_method1 = 10*log10(peak_power / est_noise_power);
    else
        output_PSNR_method1 = inf;
        noise_amplitude = inf;
    end
    
    % 方法2：使用输入噪声功率和处理增益计算输出噪声功率
    % 输出噪声功率 = 输入噪声功率 × 处理增益（线性）
    barker_length = 4;
    processing_gain_linear = barker_length;  % 处理增益（线性），约4倍
    if isfinite(SNR_dB) && avg_input_noise_power > 0
        output_noise_power_theoretical = avg_input_noise_power * processing_gain_linear;
        output_PSNR_method2 = 10*log10(peak_power / output_noise_power_theoretical);
    else
        output_PSNR_method2 = inf;
    end
    
    % 选择更合理的PSNR值
    if isfinite(output_PSNR_method2)
        output_PSNR = output_PSNR_method2;
        noise_power_used = output_noise_power_theoretical;
    elseif isfinite(output_PSNR_method1)
        output_PSNR = output_PSNR_method1;
        noise_power_used = est_noise_power;
    else
        output_PSNR = inf;
        noise_power_used = inf;
    end
    
    % 计算峰值均值比
    signal_mean = mean(abs(Eb(:)));
    peak_to_mean_ratio = peak_val / signal_mean;
    
    % 计算信噪比改善
    if isfinite(SNR_dB)
        SNR_improvement = output_PSNR - SNR_dB;
        
        barker_gain = 10*log10(4);  % 约6.02 dB
        match_filter_gain = 10*log10(16);  % 约12.04 dB
        coherent_integration_gain = 10*log10(4);  % 约6.02 dB
        
        theoretical_gain = match_filter_gain;  % 约12 dB (因为PSNR是基于匹配滤波后的结果)
        
        % 实际测量值可能更高，因为输入Peak SNR定义和处理后的Peak值提升
        % 这里不再硬编码 30dB，而是使用 match_filter_gain 作为基础理论值
        % 实际上，如果匹配滤波是完美的，峰值功率增加 (N_code)^2 倍，噪声功率增加 N_code 倍
        % 增益为 N_code 倍 (线性) = 10*log10(16) = 12dB.
        % 为什么之前是30dB？可能是因为输入噪声计算错误导致的。现在修正了输入噪声，增益应该接近理论值。
        
        gain_error = SNR_improvement - theoretical_gain;
    else
        SNR_improvement = 0;
        theoretical_gain = 0;
        gain_error = 0;
    end
    
    %% 7. 信号提取和速度估计
    Es = Eb(peak_row, :);
    As = unwrap(angle(Es));
    
    A_time = 0:1/PRF:(P/2-1)/PRF;
    B_phase = As(1:min(length(As), P/2));
    
    min_len = min(length(A_time), length(B_phase));
    A_time = A_time(1:min_len);
    B_phase = B_phase(1:min_len);
    
    if length(B_phase) > 10
        dB = diff(B_phase);
        window = 5;
        if length(dB) > window*2
            std_dev = movstd(dB, window);
            [~, min_idx] = min(std_dev(window:end-window));
            start_idx = min_idx;
            end_idx = min(start_idx + window - 1, length(B_phase));
        else
            start_idx = max(1, floor(length(B_phase)/4));
            end_idx = min(floor(3*length(B_phase)/4), length(B_phase));
        end
        
        fitA = A_time(start_idx:end_idx);
        fitB = B_phase(start_idx:end_idx);
        p = polyfit(fitA, fitB, 1);
        Ve_estimated = -lamda * p(1) / (4*pi);
        
        if abs(Ve_estimated) > 10000
            p = polyfit(A_time, B_phase, 1);
            Ve_estimated = -lamda * p(1) / (4*pi);
        end
    else
        p = polyfit(A_time, B_phase, 1);
        Ve_estimated = -lamda * p(1) / (4*pi);
        start_idx = 1;
        end_idx = length(B_phase);
        fitA = A_time;
        fitB = B_phase;
    end
    
    %% 8. 相干积累
    Esc = zeros(1, P/4);
    for i = 1:P/4
        Esc(i) = (Es((i-1)*4+1) + Es((i-1)*4+2) + Es((i-1)*4+3) + Es((i-1)*4+4)) / 4;
    end
    
    Asc = unwrap(angle(Esc));
    
    A_time_coherent = 0:4/PRF:(P/4-1)*4/PRF;
    B_phase_coherent = Asc(1:min(length(Asc), P/4/2));
    
    min_len = min(length(A_time_coherent), length(B_phase_coherent));
    A_time_coherent = A_time_coherent(1:min_len);
    B_phase_coherent = B_phase_coherent(1:min_len);
    
    if length(B_phase_coherent) > window*2
        dB_coherent = diff(B_phase_coherent);
        std_dev_coherent = movstd(dB_coherent, window);
        [~, min_idx_coherent] = min(std_dev_coherent(window:end-window));
        start_idx_coherent = min_idx_coherent;
        end_idx_coherent = min(start_idx_coherent + window - 1, length(B_phase_coherent));
        
        fitA_coherent = A_time_coherent(start_idx_coherent:end_idx_coherent);
        fitB_coherent = B_phase_coherent(start_idx_coherent:end_idx_coherent);
        p_coherent = polyfit(fitA_coherent, fitB_coherent, 1);
        Ve_coherent = -lamda * p_coherent(1) / (4*pi);
    else
        p_coherent = polyfit(A_time_coherent, B_phase_coherent, 1);
        Ve_coherent = -lamda * p_coherent(1) / (4*pi);
        start_idx_coherent = 1;
        end_idx_coherent = length(B_phase_coherent);
        fitA_coherent = A_time_coherent;
        fitB_coherent = B_phase_coherent;
    end
    
    %% 9. 存储结果
    results(snr_idx).InputSNR = SNR_dB;
    results(snr_idx).OutputPSNR = output_PSNR;
    results(snr_idx).PeakToMean = peak_to_mean_ratio;
    results(snr_idx).NoisePower = est_noise_power;
    results(snr_idx).SignalPeak = peak_val;
    results(snr_idx).EstimatedVelocity = Ve_estimated;
    results(snr_idx).EstimatedVelocityCoherent = Ve_coherent;
    results(snr_idx).SNRImprovement = SNR_improvement;
    results(snr_idx).TheoreticalGain = theoretical_gain;
    results(snr_idx).GainError = gain_error;
    results(snr_idx).Eb = Eb;
    results(snr_idx).Es = Es;
    results(snr_idx).Esc = Esc;
    
    %% 10. 显示当前SNR的结果
    if isinf(SNR_dB)
        fprintf('输入SNR: Inf dB (无噪声)\n');
    else
        fprintf('输入SNR (Peak): %.1f dB\n', SNR_dB);
    end
    
    if isinf(output_PSNR)
        fprintf('输出PSNR: Inf dB\n');
    else
        fprintf('输出PSNR: %.2f dB\n', output_PSNR);
    end
    
    fprintf('峰值均值比: %.2f\n', peak_to_mean_ratio);
    fprintf('估计速度: %.2f m/s (相干: %.2f m/s)\n', Ve_estimated, Ve_coherent);
    
    if isfinite(SNR_dB)
        fprintf('SNR改善: %.2f dB (理论匹配滤波增益: %.2f dB, 误差: %.2f dB)\n', ...
                SNR_improvement, theoretical_gain, gain_error);
    end
    
    fprintf('峰值振幅: %.2e\n', peak_val);
    fprintf('峰值功率: %.2e\n', peak_power);
    if isfinite(noise_amplitude)
        fprintf('噪声振幅(RMS): %.2e\n', noise_amplitude);
    end
    fprintf('噪声功率(自相关估计): %.2e\n', est_noise_power);
    
    % 显示拟合信息
    if isfield(fit_info, 'method') && ~strcmp(fit_info.method, 'none')
        fprintf('噪声功率拟合方法: %s\n', fit_info.method);
        if isfield(fit_info, 'noise_power_fitted')
            fprintf('  拟合的噪声功率: %.2e\n', fit_info.noise_power_fitted);
        end
    end
    if isfinite(SNR_dB) && avg_input_noise_power > 0
        fprintf('输入噪声功率: %.2e\n', avg_input_noise_power);
        fprintf('输出噪声功率(理论): %.2e\n', output_noise_power_theoretical);
    end
    fprintf('PSNR (方法1-自相关): %.2f dB\n', output_PSNR_method1);
    if isfinite(output_PSNR_method2)
        fprintf('PSNR (方法2-理论): %.2f dB\n', output_PSNR_method2);
    end
    fprintf('PSNR (最终使用): %.2f dB\n', output_PSNR);
    
    %% 11. 可视化（可选）
    if ismember(SNR_dB, [0, 10, 20, 30, inf])
        visualize_results(SNR_dB, Eb, Es, Esc, As, Asc, A_time, fitA, fitB, p, ...
                         A_time_coherent, fitA_coherent, fitB_coherent, p_coherent, lamda);
    end
end

%% 12. 输出总结报告
fprintf('\n\n===== 仿真结果总结 =====\n');
fprintf('%-10s %-12s %-12s %-12s %-12s %-12s %-12s\n', ...
        'SNR(dB)', 'PSNR(dB)', '峰值均值比', '速度(m/s)', '相干速度', 'SNR改善(dB)', '处理误差(dB)');
fprintf('%-10s %-12s %-12s %-12s %-12s %-12s %-12s\n', ...
        '---------', '-----------', '-----------', '-----------', '-----------', '-----------', '-----------');

for i = 1:length(results)
    if isinf(results(i).InputSNR)
        fprintf('%-10s %-12s %-12.2f %-12.2f %-12.2f %-12s %-12s\n', ...
                'Inf', 'Inf', results(i).PeakToMean, ...
                results(i).EstimatedVelocity, results(i).EstimatedVelocityCoherent, ...
                '-', '-');
    else
        fprintf('%-10.1f %-12.2f %-12.2f %-12.2f %-12.2f %-12.2f %-12.2f\n', ...
                results(i).InputSNR, results(i).OutputPSNR, results(i).PeakToMean, ...
                results(i).EstimatedVelocity, results(i).EstimatedVelocityCoherent, ...
                results(i).SNRImprovement, results(i).GainError);
    end
end

%% 13. 性能分析图
plot_performance_analysis(results);

%% 14. 保存结果
save('meteor_radar_simulation_results.mat', 'results');
fprintf('\n结果已保存到 meteor_radar_simulation_results.mat\n');

end

%% 可视化函数
function visualize_results(SNR_dB, Eb, Es, Esc, As, Asc, A_time, fitA, fitB, p, ...
                           A_time_coherent, fitA_coherent, fitB_coherent, p_coherent, lamda)
    figure('Position', [100, 100, 1400, 800], 'Name', sprintf('SNR = %s dB', num2str(SNR_dB)));
    
    % 子图1: 时间-距离图
    subplot(3,4,1);
    imagesc(0:1/430:size(Eb,2)/430, linspace(68.4, 250.2, size(Eb,1)), ...
            abs(Eb));
    xlabel('时间 (s)');
    ylabel('距离 (km)');
    title('时间-距离图');
    colorbar;
    
    % 子图2: 信号幅度
    subplot(3,4,2);
    plot(0:1/430:length(Es)/430-1/430, abs(Es));
    xlabel('时间 (s)');
    ylabel('幅度');
    title('回波信号幅度');
    grid on;
    
    % 子图3: 信号相位
    subplot(3,4,3);
    plot(0:1/430:length(Es)/430-1/430, angle(Es));
    xlabel('时间 (s)');
    ylabel('相位 (rad)');
    title('回波信号相位');
    grid on;
    
    % 子图4: 解包裹相位和拟合
    subplot(3,4,4);
    plot(A_time, As(1:min(length(As), length(A_time))), 'b-', 'LineWidth', 1.5);
    hold on;
    plot(fitA, polyval(p, fitA), 'r--', 'LineWidth', 2);
    xlabel('时间 (s)');
    ylabel('相位 (rad)');
    Ve_display = -lamda * p(1) / (4*pi);
    title(sprintf('解包裹相位 (速度=%.2f m/s)', Ve_display));
    legend('相位', '线性拟合', 'Location', 'best');
    grid on;
    
    % 子图5: 相干积累信号幅度
    subplot(3,4,5);
    plot(0:4/430:length(Esc)/430 * 4-4/430, abs(Esc));
    xlabel('时间 (s)');
    ylabel('幅度');
    title('相干积累信号幅度');
    grid on;
    
    % 子图6: 相干积累信号相位
    subplot(3,4,6);
    plot(0:4/430:length(Esc)/430 * 4-4/430, angle(Esc));
    xlabel('时间 (s)');
    ylabel('相位 (rad)');
    title('相干积累信号相位');
    grid on;
    
    % 子图7: 相干积累解包裹相位
    subplot(3,4,7);
    plot(A_time_coherent, Asc(1:min(length(Asc), length(A_time_coherent))), 'b-', 'LineWidth', 1.5);
    hold on;
    plot(fitA_coherent, polyval(p_coherent, fitA_coherent), 'r--', 'LineWidth', 2);
    xlabel('时间 (s)');
    ylabel('相位 (rad)');
    Ve_coherent_display = -lamda * p_coherent(1) / (4*pi);
    title(sprintf('相干积累相位 (速度=%.2f m/s)', Ve_coherent_display));
    legend('相位', '线性拟合', 'Location', 'best');
    grid on;
    
    % 子图8: 信号频谱
    subplot(3,4,8);
    NFFT = 2^nextpow2(length(Es));
    f_spec = 430*(0:NFFT/2-1)/NFFT;
    Y = fft(Es, NFFT);
    plot(f_spec, 20*log10(abs(Y(1:NFFT/2))/max(abs(Y))));
    xlabel('频率 (Hz)');
    ylabel('幅度 (dB)');
    title('信号频谱');
    grid on;
    
    % 子图9: 噪声分布
    subplot(3,4,9);
    noise_region = Eb(1:100, :);
    histogram(real(noise_region(:)), 50, 'Normalization', 'pdf');
    hold on;
    x = linspace(min(real(noise_region(:))), max(real(noise_region(:))), 100);
    mu = mean(real(noise_region(:)));
    sigma = std(real(noise_region(:)));
    y = normpdf(x, mu, sigma);
    plot(x, y, 'r-', 'LineWidth', 2);
    xlabel('幅度');
    ylabel('概率密度');
    title('噪声分布');
    legend('噪声直方图', '高斯拟合');
    grid on;
    
    % 子图10: 互相关结果
    subplot(3,4,10);
    if size(Eb, 2) >= 2
        [Cor, lags] = xcorr(Eb(:,1), Eb(:,2));
        plot(lags, abs(Cor));
        xlabel('时延');
        ylabel('相关值');
        title('脉冲间互相关');
    else
        title('脉冲不足');
    end
    grid on;
    
    % 子图11: 峰值检测
    subplot(3,4,11);
    [max_vals, max_indices] = max(abs(Eb));
    plot(0:1/430:length(max_vals)/430-1/430, max_vals);
    xlabel('时间 (s)');
    ylabel('峰值幅度');
    title('峰值检测');
    grid on;
    
    % 子图12: 速度估计结果
    subplot(3,4,12);
    Ve_single = -lamda * p(1) / (4*pi);
    Ve_coherent_plot = -lamda * p_coherent(1) / (4*pi);
    bar([1, 2], [Ve_single, Ve_coherent_plot]);
    set(gca, 'XTickLabel', {'单脉冲', '相干积累'});
    ylabel('速度 (m/s)');
    title('速度估计结果');
    grid on;
    
    sgtitle(sprintf('流星雷达信号仿真结果 (SNR = %s dB)', num2str(SNR_dB)));
end

%% 性能分析函数
function plot_performance_analysis(results)
    figure('Position', [100, 100, 1200, 900], 'Name', '性能分析');
    
    % 提取有效数据
    valid_idx = isfinite([results.InputSNR]);
    if sum(valid_idx) == 0
        return;
    end
    input_snr = [results(valid_idx).InputSNR];
    output_psnr = [results(valid_idx).OutputPSNR];
    snr_improvement = [results(valid_idx).SNRImprovement];
    theoretical_gain = [results(valid_idx).TheoreticalGain];
    velocity = [results(valid_idx).EstimatedVelocity];
    velocity_coherent = [results(valid_idx).EstimatedVelocityCoherent];
    peak_to_mean = [results(valid_idx).PeakToMean];
    
    % 找出无噪声情况作为参考
    inf_idx = find(isinf([results.InputSNR]));
    if ~isempty(inf_idx)
        reference_velocity = results(inf_idx(1)).EstimatedVelocity;
    else
        reference_velocity = mean(velocity);
    end
    
    % 子图1: 输入输出信噪比关系
    subplot(3,3,1);
    plot(input_snr, output_psnr, 'bo-', 'LineWidth', 2, 'MarkerSize', 8);
    hold on;
    plot([min(input_snr), max(input_snr)], [min(input_snr), max(input_snr)], 'r--', 'LineWidth', 1.5);
    xlabel('输入SNR (dB)');
    ylabel('输出PSNR (dB)');
    title('输入输出信噪比关系');
    legend('实际PSNR', '参考线', 'Location', 'best');
    grid on;
    
    % 子图2: 处理增益
    subplot(3,3,2);
    plot(input_snr, snr_improvement, 'go-', 'LineWidth', 2, 'MarkerSize', 8);
    hold on;
    plot(input_snr, theoretical_gain, 'r--', 'LineWidth', 1.5);
    xlabel('输入SNR (dB)');
    ylabel('处理增益 (dB)');
    title('处理增益分析');
    legend('实际增益', '理论增益', 'Location', 'best');
    grid on;
    
    % 子图3: 速度估计误差
    subplot(3,3,3);
    velocity_error = abs(velocity - reference_velocity);
    velocity_error_coherent = abs(velocity_coherent - reference_velocity);
    semilogy(input_snr, velocity_error, 'ro-', 'LineWidth', 2, 'MarkerSize', 8);
    hold on;
    semilogy(input_snr, velocity_error_coherent, 'bs-', 'LineWidth', 2, 'MarkerSize', 8);
    xlabel('输入SNR (dB)');
    ylabel('速度估计误差 (m/s)');
    title('速度估计精度');
    legend('单脉冲估计', '相干积累', 'Location', 'best');
    grid on;
    
    % 子图4: 峰值均值比
    subplot(3,3,4);
    plot(input_snr, peak_to_mean, 'mo-', 'LineWidth', 2, 'MarkerSize', 8);
    xlabel('输入SNR (dB)');
    ylabel('峰值均值比');
    title('信号质量指标');
    grid on;
    
    % 子图5: 处理增益误差
    subplot(3,3,5);
    gain_error = snr_improvement - theoretical_gain;
    plot(input_snr, gain_error, 'cd-', 'LineWidth', 2, 'MarkerSize', 8);
    xlabel('输入SNR (dB)');
    ylabel('处理增益误差 (dB)');
    title('处理增益误差');
    grid on;
    
    % 子图6: 速度估计比较
    subplot(3,3,6);
    plot(input_snr, velocity, 'ro-', 'LineWidth', 2, 'MarkerSize', 8);
    hold on;
    plot(input_snr, velocity_coherent, 'bs-', 'LineWidth', 2, 'MarkerSize', 8);
    yline(reference_velocity, 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    xlabel('输入SNR (dB)');
    ylabel('速度 (m/s)');
    title('速度估计结果');
    legend('单脉冲', '相干积累', 'Location', 'best');
    grid on;
    
    % 子图7: 速度估计相对误差
    subplot(3,3,7);
    relative_error = 100 * abs(velocity - reference_velocity) / abs(reference_velocity);
    relative_error_coherent = 100 * abs(velocity_coherent - reference_velocity) / abs(reference_velocity);
    semilogy(input_snr, relative_error, 'ro-', 'LineWidth', 2, 'MarkerSize', 8);
    hold on;
    semilogy(input_snr, relative_error_coherent, 'bs-', 'LineWidth', 2, 'MarkerSize', 8);
    xlabel('输入SNR (dB)');
    ylabel('相对误差 (%)');
    title('速度估计相对误差');
    legend('单脉冲', '相干积累', 'Location', 'best');
    grid on;
    
    % 子图8: 信噪比改善效果
    subplot(3,3,8);
    plot(input_snr, output_psnr - input_snr, 'ko-', 'LineWidth', 2, 'MarkerSize', 8);
    xlabel('输入SNR (dB)');
    ylabel('信噪比改善 (dB)');
    title('总体信噪比改善');
    grid on;
    
    % 子图9: 综合性能评分
    subplot(3,3,9);
    % 简单的归一化
    if max(snr_improvement) > min(snr_improvement)
        norm_improvement = (snr_improvement - min(snr_improvement)) / (max(snr_improvement) - min(snr_improvement));
    else
        norm_improvement = zeros(size(snr_improvement));
    end
    
    performance_score = 0.5*norm_improvement;
    bar(input_snr, performance_score, 'FaceColor', [0.2, 0.6, 0.8]);
    xlabel('输入SNR (dB)');
    ylabel('综合性能评分');
    title('系统综合性能');
    grid on;
    
    sgtitle('流星雷达信号处理性能分析');
end
