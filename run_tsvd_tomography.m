%% TSVD for limited-data X-ray tomography  (MATH 176 Mini Project)
% Question: How do the number and angular range of projections change the singular values, the error-minimizing truncation index k_opt and the relative error, and can the discrepancy principle still choose k?

clear; clc; close all;
assert(exist('radon','file')==2 && exist('imrotate','file')==2 && exist('phantom','file')==2, ...
    'Image Processing Toolbox required (radon, imrotate, phantom). Type: which radon');

%% 1. Parameters
prm.seed      = 2026;                    % trial t uses rng(seed + t)
prm.N         = 32;                      % image is N x N
prm.alpha     = 10*exp(1)*sqrt(3)/pi;    % "strange angle" in degrees
prm.nu        = [1 2];                   % safety factors nu_dp
prm.nuMain    = 2;                       % nu_dp used in the heat map and figures
prm.noise     = [0.001 0.01 0.05];       % relative noise level ||e|| / ||b_clean||
prm.nTrials   = 10;                      % noise realizations per setting
prm.noiseHeat = 0.01;                    % noise level for heat map and reconstructions
prm.plots     = true;
cfgAngles  = [45 45 45];                 % main table: number of angles
cfgRange   = [180 90 30];                % main table: angular range (degrees)
heatAngles = [5 10 20 40];               % heat map: number of angles
heatRange  = [30 60 90 180];             % heat map: angular range (degrees)

prm.Ximg  = phantom('Modified Shepp-Logan', prm.N);   % true image (N x N)
prm.xtrue = prm.Ximg(:);

diary off; if exist('results_tomo.txt','file'), delete('results_tomo.txt'); end
diary('results_tomo.txt');

%% 2. Build matrices and SVD
for c = 1:3
    S(c) = makeSetup(prm, cfgAngles(c), cfgRange(c));
end
S10 = makeSetup(prm, 10, 180);

fprintf('Numerical rank and sigma_r/sigma_1 (rank tolerance = MATLAB rank default)\n');
sets = {S(1), S(2), S(3), S10};
names = {'45 angles, 180 deg', '45 angles, 90 deg', '45 angles, 30 deg', '10 angles, 180 deg'};
for q = 1:4
    fprintf('%-20s rank %4d of %d,  sigma_r/sigma_1 = %.2e\n', names{q}, sets{q}.r, prm.N^2, sets{q}.s(end)/sets{q}.s(1));
end

fprintf('\nData/model mismatch (no-crime data vs A*x), percent of ||b||\n');
for c = 1:3
    b0 = noCrimeData(prm, S(c).theta);
    fprintf('%3d angles, %3d deg: %.2f%%\n', cfgAngles(c), cfgRange(c), 100*norm(b0 - S(c).A*prm.xtrue)/norm(b0));
end

%% 3. Figure 1: singular values
if prm.plots
    figure(1); clf
    for q = 1:4
        semilogy(sets{q}.s / sets{q}.s(1), 'LineWidth', 1.5); hold on
    end
    legend(names); xlabel('index i'); ylabel('\sigma_i / \sigma_1'); title('Singular values');
    saveas(gcf, 'fig1_singular_values.png');
end

%% 4. Main tables (prm.nTrials noise realizations per row)
iMain = find(prm.nu == prm.nuMain);
fprintf('\nTABLE 1: TSVD at k_opt vs. baselines (relative error, Eq. 4.9, as a fraction)\n');
fprintf('Range  Noise  Crime  k_opt  err(k_opt)  err(pseudoinv)  err(Tikhonov, best lambda)\n');
T = struct();
for c = 1:3
    for n = 1:numel(prm.noise)
        for crime = [false true]
            a = averageTrials(prm, S(c), prm.noise(n), crime);
            T(c,n,crime+1).a = a;
            fprintf('%3d   %5.1f%%   %-3s   %5.0f   %.3f       %.3e        %.3f\n', cfgRange(c), ...
                100*prm.noise(n), yesno(crime), a.kOpt, a.errOpt, a.errPinv, a.errTik);
        end
    end
end
fprintf('\nTABLE 2: discrepancy principle (Eq. 5.5 for TSVD, Eq. 5.6 for Tikhonov)\n');
fprintf('"full" = percent of trials in which the residual never fell below nu_dp*||e|| (k_DP set to full numerical rank r)\n');
fprintf('Range  Noise  Crime  nu_dp  k_DP  err(k_DP)  full(%%)  err(Tik, lambda_DP)\n');
for c = 1:3
    for n = 1:numel(prm.noise)
        for crime = [false true]
            a = T(c,n,crime+1).a;
            for q = 1:numel(prm.nu)
                fprintf('%3d   %5.1f%%   %-3s    %3.1f   %5.0f   %.3f      %5.0f    %.3f\n', cfgRange(c), ...
                    100*prm.noise(n), yesno(crime), prm.nu(q), a.kDP(q), a.errDP(q), 100*a.fullDP(q), a.errTikDP(q));
            end
        end
    end
end

fprintf('\nTABLE 3: relative residual at full rank vs. thresholds nu*noise\n');
fprintf('Range  Noise  Crime  resFull  thr(nu=%g)  thr(nu=%g)\n', prm.nu(1), prm.nu(2));
for c = 1:3
    for n = 1:numel(prm.noise)
        for crime = [false true]
            fprintf('%3d   %5.1f%%   %-3s   %.4f   %.4f     %.4f\n', cfgRange(c), 100*prm.noise(n), ...
                yesno(crime), T(c,n,crime+1).a.resFull, prm.nu(1)*prm.noise(n), prm.nu(2)*prm.noise(n));
        end
    end
end

%% 5. Heat map: number of angles x angular range (no inverse crime)
errMap = zeros(4,4); kMap = zeros(4,4); dpMap = zeros(4,4);
for i = 1:4
    for j = 1:4
        Sh = makeSetup(prm, heatAngles(i), heatRange(j));
        a = averageTrials(prm, Sh, prm.noiseHeat, false);
        errMap(i,j) = a.errOpt; kMap(i,j) = a.kOpt; dpMap(i,j) = a.errDP(iMain);
    end
end
fprintf('\nHEAT MAP (no inverse crime, noise %.1f%%): rows = number of angles %s, columns = range %s deg\n', ...
    100*prm.noiseHeat, mat2str(heatAngles), mat2str(heatRange));
fprintf('err(k_opt):\n'); disp(errMap); fprintf('k_opt:\n'); disp(kMap);
fprintf('err(k_DP), nu_dp = %.1f:\n', prm.nuMain); disp(dpMap);
if prm.plots
    figure(2); clf
    subplot(1,3,1); showMap(errMap, heatRange, heatAngles, 'err at k_{opt}', '%.2f');
    subplot(1,3,2); showMap(kMap,   heatRange, heatAngles, 'k_{opt}', '%.0f');
    subplot(1,3,3); showMap(dpMap,  heatRange, heatAngles, sprintf('err at k_{DP} (\\nu_{dp}=%g)', prm.nuMain), '%.2f');
    saveas(gcf, 'fig2_heatmap.png');
end

%% 6. Figure 3: reconstructions (no inverse crime, one noise realization)
if prm.plots
    figure(3); clf
    for c = 1:3
        r = oneTrial(prm, S(c), prm.noiseHeat, false, prm.seed);
        pics = {prm.xtrue, tsvdSolve(S(c), r.b, r.kOpt), tsvdSolve(S(c), r.b, r.kDP(iMain)), r.xTik};
        ttl = {sprintf('truth (%d deg)', cfgRange(c)), ...
               sprintf('TSVD k_{opt}=%d, err %.2f', r.kOpt, r.errOpt), ...
               sprintf('TSVD k_{DP}=%d, err %.2f', r.kDP(iMain), r.errDP(iMain)), ...
               sprintf('Tik (oracle \\lambda), err %.2f', r.errTik)};
        for q = 1:4
            subplot(3,4,(c-1)*4+q); imagesc(reshape(pics{q}, prm.N, prm.N), [0 1]);
            colormap(gray); axis image off; title(ttl{q}, 'FontSize', 8);
        end
    end
    saveas(gcf, 'fig3_reconstructions.png');
end
diary off;

%% FUNCTIONS

function S = makeSetup(prm, nAng, rangeDeg)
% Measurement matrix (column by column with radon, as in XR01_matrix_comp.m) and its SVD.
S.theta = -90 + (0:nAng-1)/nAng*rangeDeg;       % equally spaced, end point excluded
N = prm.N;
nDet = size(radon(zeros(N), S.theta(1)), 1);
A = zeros(nDet*nAng, N^2);
for p = 1:N^2
    e = zeros(N); e(p) = 1;
    R = radon(e, S.theta);
    A(:, p) = R(:);
end
S.A = A;
[U, s, V] = svd(A, 'econ');
s = diag(s);
S.r = sum(s > max(size(A))*eps(s(1)));          % numerical rank (same tolerance as MATLAB rank)
S.U = U(:, 1:S.r); S.s = s(1:S.r); S.V = V(:, 1:S.r);
end

function b0 = noCrimeData(prm, theta)
% Clean data WITHOUT inverse crime (XR02_data_comp.m): rotate the image by a
% "strange angle", then measure at the shifted angles.
xr = imrotate(prm.Ximg, prm.alpha, 'nearest', 'crop');
R = radon(xr, theta + prm.alpha);
b0 = R(:);
end

function r = oneTrial(prm, S, noise, crime, seed)
x = prm.xtrue;
if crime, b0 = S.A * x; else, b0 = noCrimeData(prm, S.theta); end
rng(seed);
e = randn(size(b0));
e = e * noise * norm(b0) / norm(e);              % ||e|| = noise*||b0||, known
b = b0 + e; ne = norm(e);

% TSVD solutions x_k = sum_{i<=k} (u_i'b/s_i) v_i, for every k at once
beta = S.U' * b;  c = beta ./ S.s;
vx = S.V' * x;    nx2 = x' * x;
errCurve = sqrt(max(nx2 - 2*cumsum(c.*vx) + cumsum(c.^2), 0) / nx2);   % Eq. (4.9), as fraction
resCurve = sqrt(max(b'*b - cumsum(beta.^2), 0));  % ||A x_k - b||
r.resFull = resCurve(end) / norm(b);
[r.errOpt, r.kOpt] = min(errCurve);
r.errPinv = errCurve(end);                       % k = numerical rank r: pseudoinverse solution

% Discrepancy principle, Hansen Eq. (5.5): largest k with ||A x_k - b|| >= nu*||e||
nNu = numel(prm.nu);
r.kDP = zeros(1,nNu); r.errDP = zeros(1,nNu); r.fullDP = zeros(1,nNu);
for q = 1:nNu
    idx = find(resCurve >= prm.nu(q)*ne, 1, 'last');
    if isempty(idx)
        kd = 1;                                    % even k = 1 is already below threshold
    else
        kd = idx;                                  % if resCurve(end) >= thr, kd = numel(resCurve) = rank r
    end
    r.fullDP(q) = (kd == numel(resCurve));       % true when residual never drops below nu*||e||
    r.kDP(q) = kd; r.errDP(q) = errCurve(kd);
end

% Tikhonov: filter factors f = s^2/(s^2+lambda^2), x_lam = V*(f.*beta./s)
lam = S.s(1) * logspace(-6, 0, 121);             % grid for the error-minimizing ("oracle") lambda
r.errTik = inf;
for q = 1:numel(lam)
    f = S.s.^2 ./ (S.s.^2 + lam(q)^2);
    cf = f .* c;
    e2 = sqrt(max(nx2 - 2*(cf'*vx) + cf'*cf, 0) / nx2);
    if e2 < r.errTik, r.errTik = e2; lamOpt = lam(q); end
end
f = S.s.^2 ./ (S.s.^2 + lamOpt^2); r.xTik = S.V * (f .* c);
% Tikhonov with the discrepancy principle, Hansen Eq. (5.6): ||A x_lam - b|| = nu*||e||
rOut2 = max(b'*b - beta'*beta, 0);               % part of b outside range(A)
resTik = @(l) sqrt(rOut2 + sum(((l^2 ./ (S.s.^2 + l^2)) .* beta).^2));
lo = S.s(1)*1e-8; hi = S.s(1)*1e2;
r.errTikDP = zeros(1,nNu);
for q = 1:nNu
    thr = prm.nu(q) * ne;
    if resTik(lo) >= thr, lamDP = lo;            % threshold cannot be reached
    elseif resTik(hi) <= thr, lamDP = hi;
    else, lamDP = exp(fzero(@(t) resTik(exp(t)) - thr, [log(lo), log(hi)]));
    end
    f = S.s.^2 ./ (S.s.^2 + lamDP^2); cf = f .* c;
    r.errTikDP(q) = sqrt(max(nx2 - 2*(cf'*vx) + cf'*cf, 0) / nx2);
end
r.b = b;
end

function a = averageTrials(prm, S, noise, crime)
% Mean over prm.nTrials noise realizations (trial t uses rng(seed + t)).
m = prm.nTrials; nNu = numel(prm.nu);
kOpt = zeros(m,1); errOpt = kOpt; errPinv = kOpt; errTik = kOpt; resFull = kOpt;
kDP = zeros(m,nNu); errDP = kDP; fullDP = kDP; errTikDP = kDP;
for t = 1:m
    r = oneTrial(prm, S, noise, crime, prm.seed + t);
    kOpt(t) = r.kOpt; errOpt(t) = r.errOpt; errPinv(t) = r.errPinv; errTik(t) = r.errTik;
    resFull(t) = r.resFull;
    kDP(t,:) = r.kDP; errDP(t,:) = r.errDP; fullDP(t,:) = r.fullDP; errTikDP(t,:) = r.errTikDP;
end
a.kOpt = mean(kOpt); a.errOpt = mean(errOpt); a.errPinv = mean(errPinv); a.errTik = mean(errTik);
a.resFull = mean(resFull);
a.kDP = mean(kDP,1); a.errDP = mean(errDP,1); a.fullDP = mean(fullDP,1); a.errTikDP = mean(errTikDP,1);
end

function x = tsvdSolve(S, b, k)
x = S.V(:,1:k) * ((S.U(:,1:k)' * b) ./ S.s(1:k));
end

function s = yesno(flag)
if flag, s = 'Yes'; else, s = 'No'; end
end

function showMap(M, xv, yv, ttl, fmt)
imagesc(M); axis xy; colorbar
set(gca, 'XTick', 1:numel(xv), 'XTickLabel', xv, 'YTick', 1:numel(yv), 'YTickLabel', yv);
xlabel('range (deg)'); ylabel('number of angles'); title(ttl);
midVal = (min(M(:)) + max(M(:))) / 2;
for i = 1:size(M,1)
    for j = 1:size(M,2)
        txtCol = 'w';
        if M(i,j) > midVal, txtCol = 'k'; end
        text(j, i, sprintf(fmt, M(i,j)), 'HorizontalAlignment', 'center', 'Color', txtCol);
    end
end
end