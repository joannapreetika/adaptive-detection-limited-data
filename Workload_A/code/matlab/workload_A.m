%% WORKLOAD A - harness validation and CFAR
% Run section by section (Ctrl+Enter). Each section saves ../../results/mat/A*.mat with the shared fields:
%   exp, cfg, xaxis, xlabel, curves, curve_names, takeaway   (+ experiment-specific extras)
% Needs: R2022a+ (pagemldivide), Statistics & ML Toolbox (ncx2cdf, betapdf, ncfcdf).
clear; clc; rng(1);
N = 16; sigma2 = 1; theta_t = 0; theta_j = [-40 10 20]; jnr_dB = 35; Pfa = 1e-3;
p  = steer(N, theta_t);
R0 = make_cov(N, sigma2, theta_j, jnr_dB);
pRp = real(p'*(R0\p));
alpha_for = @(snr) sqrt(snr/pRp);                 % SNR = |alpha|^2 p'R^-1 p
cfg = struct('N',N,'sigma2',sigma2,'theta_t',theta_t,'theta_j',theta_j,'jnr_dB',jnr_dB,'Pfa',Pfa);
out = fullfile('..','..','results','mat');  % run from code/matlab
if ~exist(out,'dir'), mkdir(out); end
names = {'AMF (Wald)','Kelly (GLRT)','Rao'};

%% A1  Known-R matched filter: Pfa = exp(-eta), Pd = Marcum-Q
M0 = 1e6;  w = R0\p;
[x, ~] = gen_data(R0, 0, M0, 0, p);
T0 = abs(w'*x).^2 / pRp;
eta = linspace(0, 13, 53);
pfa_mc = arrayfun(@(e) mean(T0 > e), eta);
eta3 = -log(Pfa);  snr_dB = -2:18;  M1 = 4e4;  pd_mc = zeros(size(snr_dB));
for i = 1:numel(snr_dB)
    [x, ~] = gen_data(R0, 0, M1, alpha_for(10^(snr_dB(i)/10)), p);
    pd_mc(i) = mean(abs(w'*x).^2/pRp > eta3);
end
pd_th = 1 - ncx2cdf(2*eta3, 2, 2*10.^(snr_dB/10));   % = marcumq(sqrt(2 SNR), sqrt(2 eta))
figure; subplot(1,2,1); semilogy(eta, exp(-eta), '--', eta, pfa_mc, 'o'); grid on
xlabel('\eta'); ylabel('P_{FA}'); legend('e^{-\eta}', 'MC')
subplot(1,2,2); plot(snr_dB, pd_th, '--', snr_dB, pd_mc, 'o'); grid on
xlabel('SNR (dB)'); ylabel('P_D'); legend('Marcum Q', 'MC')
S = struct('exp','A1_mf','cfg',cfg,'xaxis',snr_dB,'xlabel','SNR (dB)', ...
    'curves',[pd_mc; pd_th],'eta',eta,'pfa_mc',pfa_mc,'pfa_th',exp(-eta), ...
    'takeaway','Known-R MF matches exp(-eta) and Marcum-Q');
S.curve_names = {'Pd MC','Pd Marcum'};  save(fullfile(out,'A1_mf.mat'), '-struct', 'S')

%% A2  Empirical Pfa(eta): Kelly vs (1-eta)^(K-N+1); AMF and Rao vs exact rho-integrals
Ks = [18 24 32 48];  M = 4e5;  figure
for k = 1:numel(Ks)
    K = Ks(k);  T = run_trials(R0, K, M, 0, p, []);
    for t = 1:3
        e = linspace(0, quantile_(T(:,t), 1-3e-5), 40);
        mc = arrayfun(@(v) mean(T(:,t) > v), e);
        th = arrayfun(@(v) finiteK_theory('pfa', t, v, N, K), e);
        subplot(1,3,t); semilogy(e, th, '-', e, mc, 'o'); hold on; grid on; title(names{t})
    end
end
S = struct('exp','A2_pfa','cfg',cfg,'xaxis',Ks,'xlabel','K', ...
    'takeaway','Empirical Pfa(eta) of all three adaptive tests matches exact finite-K theory');
S.curves = []; S.curve_names = names; save(fullfile(out,'A2_pfa.mat'), '-struct', 'S')

%% A3  CFAR: thresholds across very different interference layouts (K = 24)
K = 24;  M = 6e5;
lay(1) = struct('name','L1: 3 jammers, 35 dB','th',[-40 10 20],'jnr',[35 35 35],'s2',1);
lay(2) = struct('name','L2: 1 jammer at 5 deg, 50 dB','th',5,'jnr',50,'s2',1);
lay(3) = struct('name','L3: 6 jammers, 20-45 dB','th',[-60 -35 -15 15 35 60],'jnr',20:5:45,'s2',1);
lay(4) = struct('name','L4: white noise, sigma2 = 10','th',[],'jnr',[],'s2',10);
eta_tab = zeros(4,3);  eta_load = zeros(4,1);  load10 = @(S) S + 10*K*eye(N);  % negative control
for i = 1:4
    R = make_cov(N, lay(i).s2, lay(i).th, lay(i).jnr);
    eta_tab(i,:) = calib(R, N, K, Pfa, [], M);
    e = calib(R, N, K, Pfa, load10, 2e5);  eta_load(i) = e(1);
end
eta_exact = arrayfun(@(t) finiteK_theory('eta', t, Pfa, N, K), 1:3);
disp(array2table(eta_tab, 'VariableNames', {'AMF','Kelly','Rao'}, 'RowNames', {lay.name}))
S = struct('exp','A3_cfar','cfg',cfg,'xaxis',1:4,'xlabel','layout','curves',eta_tab, ...
    'eta_exact',eta_exact,'eta_loaded_amf',eta_load, ...
    'takeaway','Unloaded thresholds identical across layouts (CFAR); loaded AMF thresholds are not');
S.curve_names = names; S.layout_names = {lay.name}; save(fullfile(out,'A3_cfar.mat'), '-struct', 'S')

%% A4  SINR loss of w = S^-1 p vs RMB:  rho ~ Beta(K-N+2, N-1), mean (K-N+2)/(K+1)
Ks = [17 18 20 22 24 26 29 32 36 40 48 56 64 80 96 128 160];  Mk = 2e4;  mloss = zeros(size(Ks));
for k = 1:numel(Ks)
    [~, X] = gen_data(R0, Ks(k), Mk, 0, p);
    S = pagemtimes(X, 'none', X, 'ctranspose');
    W = reshape(pagemldivide(S, repmat(p,1,1,Mk)), N, Mk);
    rho = abs(p'*W).^2 ./ (real(sum(conj(W).*(R0*W), 1)) * pRp);
    mloss(k) = mean(rho);
end
figure; semilogx(Ks, 10*log10(mloss), 'o', Ks, 10*log10((Ks-N+2)./(Ks+1)), '--'); grid on
yline(-3); xline(29); xlabel('K'); ylabel('mean SINR loss (dB)')
S = struct('exp','A4_sinr','cfg',cfg,'xaxis',Ks,'xlabel','K', ...
    'curves',[mloss; (Ks-N+2)./(Ks+1)],'takeaway','SINR loss follows Beta(K-N+2,N-1); 3 dB at K=29');
S.curve_names = {'mean loss MC','RMB mean'}; save(fullfile(out,'A4_sinr.mat'), '-struct', 'S')

%% A5  H1 path: MC Pd with MC thresholds vs exact finite-K Pd  (K = 24, 48)
snr_dB = 4:25;  M = 3e4;
for K = [24 48]
    eta_mc = calib(R0, N, K, Pfa, [], 1e6);
    pdmc = zeros(numel(snr_dB),3);  pdth = pdmc;
    for i = 1:numel(snr_dB)
        snr = 10^(snr_dB(i)/10);
        T = run_trials(R0, K, M, alpha_for(snr), p, []);
        pdmc(i,:) = mean(T > eta_mc, 1);
        for t = 1:3
            pdth(i,t) = finiteK_theory('pd', t, finiteK_theory('eta', t, Pfa, N, K), N, K, snr);
        end
    end
    figure; plot(snr_dB, pdth, '-', snr_dB, pdmc, 'o'); grid on; title(sprintf('K = %d', K))
    S = struct('exp',sprintf('A5_pd_K%d',K),'cfg',cfg,'xaxis',snr_dB,'xlabel','SNR (dB)', ...
        'curves',pdmc,'pd_theory',pdth,'takeaway','MC Pd matches exact finite-K Pd');
    S.curve_names = names; save(fullfile(out,sprintf('A5_pd_K%d.mat',K)), '-struct', 'S')
end

%% A6  Reference threshold table eta(K) at Pfa = 1e-3 (S = X*X' convention)
Ks = [17 18 20 24 29 32 48 64 96];  ex = zeros(numel(Ks),3);  mc = ex;
for k = 1:numel(Ks)
    for t = 1:3, ex(k,t) = finiteK_theory('eta', t, Pfa, N, Ks(k)); end
    mc(k,:) = calib(R0, N, Ks(k), Pfa, [], 1e6);
end
disp(array2table([Ks.' ex mc], 'VariableNames', {'K','AMF','Kelly','Rao','AMF_mc','Kelly_mc','Rao_mc'}))
S = struct('exp','A6_thresholds','cfg',cfg,'xaxis',Ks,'xlabel','K','curves',ex,'eta_mc',mc, ...
    'eta_mf',-log(Pfa),'takeaway','Reference unloaded thresholds eta(K), Pfa = 1e-3');
S.curve_names = names; save(fullfile(out,'A6_thresholds.mat'), '-struct', 'S')

%% ---------------- local helpers ----------------
function T = run_trials(R, K, M, alpha, p, Strans)
if isempty(Strans), Strans = @(S) S; end
chunk = 2e4;  T = zeros(M,3);
for s = 1:chunk:M
    m = min(chunk, M-s+1);
    [x, X] = gen_data(R, K, m, alpha, p);
    T(s:s+m-1,:) = detect(x, Strans(pagemtimes(X,'none',X,'ctranspose')), p);
end
end

function q = quantile_(v, a)
v = sort(v);  q = v(ceil(a*numel(v)));
end
