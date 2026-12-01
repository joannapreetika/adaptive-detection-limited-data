%% workloadB_task1.m  --  Task 1: finite-K divergence of AMF / Kelly / Rao
% Needs on path: steer.m, make_cov.m, gen_data.m, detect.m, calib.m
% Requires R2022a+ (pagemtimes / pagemldivide, same as the shared functions).
% Base MATLAB only (no toolboxes). UNTESTED in MATLAB: run with small M first.
%
% Produces
%   B1  Pd vs SNR for K in {18,24,32,48,96} + clairvoyant MF  (+ SNR gap vs K)
%   B2  Pd vs K at fixed SNR, and K_min(Pd = 0.9) per test
%   B3  beta histograms (H0 and H1) with the exact law, and E[beta] = N/(K-N) check
%   B4  detector gaps vs E[beta]
%   B5  (tA, r) decision-region picture that explains WHY the tests differ
% and saves task1_finiteK.mat.
%
% Memory: calib's internal chunk is 1e4 trials, so for K = 96 it holds roughly
% 250 MB for X plus temporaries (~1 GB peak). Lower Kgrid max or Mcal if needed.

clear; clc; close all; rng(2026);

%% ------------------------- shared scenario ---------------------------------
N = 16; sigma2 = 1; theta_t = 0; theta_j = [-40 10 20]; jnr_dB = 35; Pfa = 1e-3;
p   = steer(N, theta_t);
R   = make_cov(N, sigma2, theta_j, jnr_dB);
pRp = real(p'*(R\p));                       % SNR = |alpha|^2 * pRp

%% ------------------------- experiment settings -----------------------------
Kgrid    = [18 20 22 24 28 32 36 40 48 64 96];   % all K > N (E[beta] finite)
Kplot    = [18 24 32 48 96];                     % subset of Kgrid for B1, B3
snr_dB   = 0:1:36;
snr_list = [12 13 14];                           % subset of snr_dB, for B2 / K_min
snr_rank = 13;                                   % SNR for ranking, beta hists, B5
Pd_tgt   = 0.9;
M        = 5e4;      % Pd trials per (K,SNR): SE <= 0.0022
chunk    = 5e3;      % trials per gen_data call (memory)
Mcal     = 5e5;      % calibration trials (~500 exceedances at Pfa = 1e-3)

names = {'AMF (Wald)','Kelly (GLRT)','Rao'};
col   = [0.85 0.33 0.10; 0 0.45 0.74; 0.47 0.67 0.19];   % same colours as sdetmid.m
ink   = [1 0.82 0.15];   % reference curves (clairvoyant, theory): visible on dark AND light themes

nK = numel(Kgrid); nS = numel(snr_dB);
alpha = sqrt(10.^(snr_dB/10)/pRp);               % real alpha is fine (circular noise)
iRank = find(snr_dB == snr_rank);

%% ------------------------- Monte Carlo sweep -------------------------------
Pd      = zeros(nS, 3, nK);       % Pd(snr, test, K)
eta     = zeros(nK, 3);           % thresholds [AMF Kelly Rao]
pfa_emp = zeros(nK, 3);           % sanity: empirical Pfa with those thresholds
tA0 = zeros(M,nK); beta0 = zeros(M,nK);          % H0
tA1 = zeros(M,nK); beta1 = zeros(M,nK);          % H1 at snr_rank
Dfix = false(M, 3, nK);                          % detection indicators at snr_rank

for ik = 1:nK
    K = Kgrid(ik);
    fprintf('K = %d (%d/%d): calibrating...\n', K, ik, nK);
    eta(ik,:) = calib(R, N, K, Pfa, [], Mcal, p);     % unloaded => CFAR
    hits = zeros(nS, 3);  fa = zeros(1, 3);
    for m0 = 1:chunk:M
        m   = min(chunk, M - m0 + 1);  idx = m0:m0+m-1;
        [x0, X] = gen_data(R, K, m);                  % x0: noise only
        S = pagemtimes(X, 'none', X, 'ctranspose');  clear X
        T0 = detect(x0, S, p);
        fa = fa + sum(T0 > eta(ik,:), 1);
        tA0(idx,ik)   = T0(:,1);
        beta0(idx,ik) = T0(:,1)./T0(:,2) - 1;         % Kelly = tA/(1+beta)
        for is = 1:nS                                 % common random numbers over SNR
            T1 = detect(x0 + alpha(is)*p, S, p);
            hits(is,:) = hits(is,:) + sum(T1 > eta(ik,:), 1);
            if is == iRank
                Dfix(idx,:,ik) = T1 > eta(ik,:);
                tA1(idx,ik)    = T1(:,1);
                beta1(idx,ik)  = T1(:,1)./T1(:,2) - 1;
            end
        end
    end
    Pd(:,:,ik)   = hits/M;
    pfa_emp(ik,:) = fa/M;
end

%% ------------------------- reference quantities ----------------------------
eta_c    = -log(Pfa);                                  % clairvoyant: Pfa = exp(-eta)
Pd_clair = marcumq1(sqrt(2*10.^(snr_dB/10)), sqrt(2*eta_c));
fine     = 0:0.05:40;
Pd_fine  = marcumq1(sqrt(2*10.^(fine/10)),  sqrt(2*eta_c));
snr90_c  = snr_at_pd(fine, Pd_fine, Pd_tgt);

Ebeta_th  = N./(Kgrid - N);
Ebeta_emp = mean(beta0, 1);
rmb_dB    = -10*log10((Kgrid - N + 2)./(Kgrid + 1));   % RMB mean SINR loss (dB)
eta_kelly_th = 1 - Pfa.^(1./(Kgrid - N + 1));          % exact Kelly threshold

snr90 = nan(nK, 3);
for ik = 1:nK
    for t = 1:3, snr90(ik,t) = snr_at_pd(snr_dB, Pd(:,t,ik), Pd_tgt); end
end
gap90 = snr90 - snr90_c;                               % SNR gap to the ceiling (dB)

Kmin = nan(numel(snr_list), 3);
for s = 1:numel(snr_list)
    is = find(snr_dB == snr_list(s));
    for t = 1:3, Kmin(s,t) = snr_at_pd(Kgrid, squeeze(Pd(is,t,:)), Pd_tgt); end
end

pairs = [2 1; 2 3; 3 1];  pairNames = {'Kelly-AMF','Kelly-Rao','Rao-AMF'};
dPd = zeros(nK,3); dSE = zeros(nK,3);                  % paired Pd differences at snr_rank
for ik = 1:nK
    D = double(Dfix(:,:,ik));
    for q = 1:3
        d = D(:,pairs(q,1)) - D(:,pairs(q,2));
        dPd(ik,q) = mean(d);  dSE(ik,q) = std(d)/sqrt(M);
    end
end

%% ------------------------- console report ----------------------------------
fprintf('\n=== Sanity checks ===\n');
fprintf('Clairvoyant threshold  -ln(Pfa) = %.3f\n', eta_c);
fprintf('%4s | %-24s | %-24s | %s\n','K','Kelly eta: calib / exact','empirical Pfa [A K R]','E[beta] emp / N/(K-N)');
for ik = 1:nK
    fprintf('%4d | %10.4f / %-10.4f | %7.1e %7.1e %7.1e | %6.3f / %6.3f\n', Kgrid(ik), ...
        eta(ik,2), eta_kelly_th(ik), pfa_emp(ik,:), Ebeta_emp(ik), Ebeta_th(ik));
end

fprintf('\n=== SNR (dB) needed for Pd = %.1f, and gap to clairvoyant (%.2f dB) ===\n', Pd_tgt, snr90_c);
fprintf('%4s | %-22s | %-22s | %s\n','K','SNR90 [AMF Kelly Rao]','gap [AMF Kelly Rao]','RMB loss');
for ik = 1:nK
    fprintf('%4d | %6.2f %6.2f %6.2f | %6.2f %6.2f %6.2f | %5.2f\n', Kgrid(ik), ...
        snr90(ik,:), gap90(ik,:), rmb_dB(ik));
end

fprintf('\n=== Pd at SNR = %d dB, with paired differences (+-2 SE) ===\n', snr_rank);
fprintf('%4s | %-20s | %s\n','K','Pd [AMF Kelly Rao]','Kelly-AMF | Kelly-Rao | Rao-AMF');
for ik = 1:nK
    fprintf('%4d | %6.3f %6.3f %6.3f | %+.3f(%.3f) %+.3f(%.3f) %+.3f(%.3f)\n', Kgrid(ik), ...
        Pd(iRank,:,ik), [dPd(ik,1) 2*dSE(ik,1) dPd(ik,2) 2*dSE(ik,2) dPd(ik,3) 2*dSE(ik,3)]);
end
fprintf('(a difference is only a real ranking if |diff| > 2 SE)\n');

fprintf('\n=== K_min for Pd = %.1f (interpolated; Inf = not reached by K=%d, -Inf = already met at K=%d) ===\n', ...
    Pd_tgt, Kgrid(end), Kgrid(1));
for s = 1:numel(snr_list)
    pc = marcumq1(sqrt(2*10^(snr_list(s)/10)), sqrt(2*eta_c));
    fprintf('SNR %2d dB (clairvoyant Pd = %.4f): AMF %.1f | Kelly %.1f | Rao %.1f\n', ...
        snr_list(s), pc, Kmin(s,:));
end

%% ------------------------- B1: Pd vs SNR -----------------------------------
figure('Name','B1: Pd vs SNR','Position',[80 80 1250 650]);
for i = 1:numel(Kplot)
    ik = find(Kgrid == Kplot(i));
    subplot(2,3,i); hold on;
    for t = 1:3, plot(snr_dB, Pd(:,t,ik), '-', 'Color', col(t,:), 'LineWidth', 1.6); end
    plot(snr_dB, Pd_clair, '--', 'Color', ink, 'LineWidth', 1.4);
    yline(Pd_tgt, ':'); grid on; ylim([0 1]);
    xlabel('SNR = |\alpha|^2 p^H R^{-1} p  (dB)'); ylabel('P_D');
    title(sprintf('K = %d,  E[\\beta] = %.2f', Kplot(i), Ebeta_th(ik)));
    if i == 1, legend([names {'clairvoyant MF'}], 'Location', 'southeast'); end
end
subplot(2,3,6); hold on;
for t = 1:3, plot(Kgrid, gap90(:,t), '-o', 'Color', col(t,:), 'LineWidth', 1.4); end
plot(Kgrid, rmb_dB, '--', 'Color', ink, 'LineWidth', 1.4); grid on;
xlabel('K'); ylabel('SNR gap at P_D = 0.9 (dB)');
title('Gap to clairvoyant'); legend([names {'RMB mean loss'}], 'Location', 'northeast');

%% ------------------------- B2: Pd vs K -------------------------------------
figure('Name','B2: Pd vs K','Position',[80 80 1250 400]);
for s = 1:numel(snr_list)
    is = find(snr_dB == snr_list(s));
    subplot(1,numel(snr_list),s); hold on;
    for t = 1:3, plot(Kgrid, squeeze(Pd(is,t,:)), '-o', 'Color', col(t,:), 'LineWidth', 1.4); end
    yline(Pd_clair(is), '--', 'Color', ink); yline(Pd_tgt, ':'); grid on; ylim([0 1]);
    for t = 1:3
        if isfinite(Kmin(s,t)), xline(Kmin(s,t), ':', 'Color', col(t,:)); end
    end
    xlabel('K'); ylabel('P_D'); title(sprintf('SNR = %d dB', snr_list(s)));
    if s == 1, legend([names {'clairvoyant'}], 'Location', 'southeast'); end
end

%% ------------------------- B3: beta histograms -----------------------------
edges = logspace(-3, 2, 70);
figure('Name','B3: beta','Position',[80 80 1250 650]);
for i = 1:numel(Kplot)
    ik = find(Kgrid == Kplot(i)); K = Kplot(i);
    subplot(2,3,i); hold on;
    histogram(beta0(:,ik), edges, 'Normalization', 'pdf', 'FaceColor', [0.5 0.5 0.5], 'FaceAlpha', 0.5);
    histogram(beta1(:,ik), edges, 'Normalization', 'pdf', 'FaceColor', col(2,:), 'FaceAlpha', 0.35);
    bb = logspace(-3, 2, 400);
    plot(bb, beta_pdf_theory(bb, N, K), '-', 'Color', ink, 'LineWidth', 1.5);
    xline(Ebeta_th(ik), 'r--', 'LineWidth', 1.3);
    set(gca, 'XScale', 'log'); xlim([3e-2 1e2]); grid on; xlabel('\beta = x^H S^{-1} x'); ylabel('pdf');
    title(sprintf('K = %d,  N/(K-N) = %.2f', K, Ebeta_th(ik)));
    if i == 1, legend('H_0', sprintf('H_1 (SNR = %d dB)', snr_rank), 'exact law (H_0)', 'N/(K-N)', 'Location', 'northwest', 'FontSize', 7); end
end
subplot(2,3,6);
loglog(Ebeta_th, Ebeta_th, 'r--', 'LineWidth', 1.3); hold on;
loglog(Ebeta_th, Ebeta_emp, 'o', 'Color', ink, 'MarkerFaceColor', ink, 'MarkerSize', 7); grid on;
xlabel('N/(K-N)'); ylabel('mean of \beta under H_0 (MC)'); title('E[\beta] check');

%% ------------------------- B4: gaps vs E[beta] -----------------------------
figure('Name','B4: gaps vs E[beta]','Position',[80 80 1000 420]);
subplot(1,2,1); hold on;
for t = 1:3, semilogx(Ebeta_th, gap90(:,t), '-o', 'Color', col(t,:), 'LineWidth', 1.4); end
set(gca, 'XScale', 'log'); grid on;
xlabel('E[\beta] = N/(K-N)'); ylabel('SNR gap at P_D = 0.9 (dB)'); legend(names, 'Location', 'northwest');
subplot(1,2,2); hold on;
for q = 1:3
    errorbar(Ebeta_th, dPd(:,q), 2*dSE(:,q), '-o', 'LineWidth', 1.3);
end
set(gca, 'XScale', 'log'); yline(0, ':', 'Color', ink); grid on;
xlabel('E[\beta] = N/(K-N)'); ylabel(sprintf('P_D difference at %d dB', snr_rank));
legend(pairNames, 'Location', 'best');

%% ------------------------- B5: (r, tA) decision regions --------------------
% r = beta - tA = energy of x orthogonal to p in the S^{-1} metric; independent of alpha.
% AMF: tA > eta_A | Kelly: tA > eta_K (1+r)/(1-eta_K) | Rao: tA > eta_R (1+r)^2/(1-eta_R (1+r))
figure('Name','B5: decision regions','Position',[80 80 1100 450]);
Kex = Kplot([1 3]);  rr = logspace(-3, 2, 400);  ns = 800;
for i = 1:2
    ik = find(Kgrid == Kex(i));  e = eta(ik,:);
    subplot(1,2,i); hold on;
    r0 = max(beta0(1:ns,ik) - tA0(1:ns,ik), 1e-6);
    r1 = max(beta1(1:ns,ik) - tA1(1:ns,ik), 1e-6);
    loglog(r1, tA1(1:ns,ik), '.', 'Color', [0.85 0.35 0.85], 'MarkerSize', 7);   % H1 (magenta)
    loglog(r0, tA0(1:ns,ik), '.', 'Color', [0.65 0.65 0.65], 'MarkerSize', 7);   % H0 (grey), on top
    loglog(rr, e(1)*ones(size(rr)), '-', 'Color', col(1,:), 'LineWidth', 1.6);
    loglog(rr, e(2)*(1+rr)/(1-e(2)), '-', 'Color', col(2,:), 'LineWidth', 1.6);
    rao = e(3)*(1+rr).^2 ./ (1 - e(3)*(1+rr));  rao(e(3)*(1+rr) >= 1) = NaN;
    loglog(rr, rao, '-', 'Color', col(3,:), 'LineWidth', 1.6);
    set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
    xlabel('r = \beta - t_A'); ylabel('t_A'); title(sprintf('K = %d: detect above each curve', Kex(i)));
    xlim([1e-2 1e2]); ylim([1e-2 1e3]);
    if i == 1, legend('H_1','H_0','AMF','Kelly','Rao','Location','southwest','FontSize',7); end
end

%% ------------------------- save --------------------------------------------
% NOTE: field names below are placeholders; rename to match the team's agreed schema.
res = struct('N',N,'sigma2',sigma2,'theta_t',theta_t,'theta_j',theta_j,'jnr_dB',jnr_dB, ...
    'Pfa',Pfa,'M',M,'Kgrid',Kgrid,'snr_dB',snr_dB,'testNames',{names}, ...
    'eta',eta,'Pd',Pd,'Pd_clair',Pd_clair,'snr90',snr90,'snr90_clair',snr90_c, ...
    'gap90',gap90,'snr_list',snr_list,'Kmin',Kmin,'Ebeta_th',Ebeta_th,'Ebeta_emp',Ebeta_emp, ...
    'rmb_dB',rmb_dB,'dPd',dPd,'dSE',dSE,'pairNames',{pairNames});
save('task1_finiteK.mat', '-struct', 'res');

%% ============================ local functions ===============================
function q = marcumq1(a, b)
% Q1(a,b) = int_b^inf x exp(-(x^2+a^2)/2) I0(a x) dx, via the exponentially-scaled Bessel I0.
% Clairvoyant MF:  Pd = Q1( sqrt(2 SNR), sqrt(2 eta) ),  eta = -ln Pfa.
    q = arrayfun(@(aa) integral(@(x) x.*exp(-(x-aa).^2/2).*besseli(0, aa*x, 1), ...
                                b, Inf, 'AbsTol', 1e-12, 'RelTol', 1e-10), a);
end

function s = snr_at_pd(x, pd, target)
% Linear interpolation of the x at which a (monotonised) Pd curve first reaches target.
% Returns -Inf if already met at x(1), +Inf if never reached.
    x = x(:); pd = cummax(pd(:));
    i = find(pd >= target, 1);
    if isempty(i), s = Inf; return; end
    if i == 1,     s = -Inf; return; end
    s = x(i-1) + (target - pd(i-1))*(x(i) - x(i-1))/(pd(i) - pd(i-1));
end

function f = beta_pdf_theory(b, N, K)
% H0 law of beta = x^H S^-1 x (unnormalised S, K > N):  u = beta/(1+beta) ~ Beta(N, K-N+1).
    a = N; c = K - N + 1;  u = b./(1+b);
    f = exp(gammaln(a+c) - gammaln(a) - gammaln(c) + (a-1)*log(u) + (c-1)*log1p(-u)) ./ (1+b).^2;
end