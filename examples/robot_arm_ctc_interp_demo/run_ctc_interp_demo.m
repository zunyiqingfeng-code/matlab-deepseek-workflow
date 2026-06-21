clear; close all; clc;

baseDir = fileparts(mfilename('fullpath'));
figDir = fullfile(baseDir, 'figures');
if ~exist(figDir, 'dir')
    mkdir(figDir);
end

T = 3.0;
dt = 0.005;
t = (0:dt:T)';
tWp = (0:0.05:T)';

qWp = makeWaypoints(tWp);
params.Kp = [420 360 300 180 140 120];
params.Kd = 2 * sqrt(params.Kp);

linearCase = simulateCase('linear', t, tWp, qWp, params);
splineCase = simulateCase('spline', t, tWp, qWp, params);

writeStats(figDir, t, linearCase, splineCase);
plotMainFigure(figDir, t, linearCase, splineCase);
plotDerivativeFigure(figDir, t, linearCase, splineCase);
plotZoomFigure(figDir, t, linearCase, splineCase);

fprintf('Figures saved to: %s\n', figDir);
fprintf('ALL_OK\n');

function qWp = makeWaypoints(tWp)
qWp = zeros(numel(tWp), 6);
qWp(:, 1) = 0.35*sin(2*pi*0.35*tWp) + 0.04*sin(2*pi*1.10*tWp);
qWp(:, 2) = 0.28*cos(2*pi*0.32*tWp + 0.50) - 0.03*sin(2*pi*0.90*tWp);
qWp(:, 3) = 0.13*sin(2*pi*1.20*tWp + 0.35) - 0.04*cos(2*pi*0.45*tWp);
qWp(:, 4) = 0.18*sin(2*pi*0.55*tWp + 1.20);
qWp(:, 5) = 0.12*cos(2*pi*0.70*tWp - 0.30);
qWp(:, 6) = 0.10*sin(2*pi*0.90*tWp + 0.80);
end

function out = simulateCase(method, t, tWp, qWp, params)
dt = t(2) - t(1);
qRef = interp1(tWp, qWp, t, method);
qdRef = timeGradient(qRef, dt);
qddRef = timeGradient(qdRef, dt);

n = numel(t);
q = zeros(n, 6);
qd = zeros(n, 6);
tau = zeros(n, 6);
q(1, :) = qRef(1, :);
qd(1, :) = qdRef(1, :);

for k = 1:n-1
    m = inertiaDiag(q(k, :));
    g = gravityTerm(q(k, :));
    d = dampingTerm(qd(k, :));
    v = qddRef(k, :) ...
        + params.Kd .* (qdRef(k, :) - qd(k, :)) ...
        + params.Kp .* (qRef(k, :) - q(k, :));
    tau(k, :) = m .* v + d + g;
    qdd = (tau(k, :) - d - g) ./ m;
    qd(k+1, :) = qd(k, :) + qdd * dt;
    q(k+1, :) = q(k, :) + qd(k+1, :) * dt;
end
tau(end, :) = tau(end-1, :);

out.method = method;
out.qRef = qRef;
out.qdRef = qdRef;
out.qddRef = qddRef;
out.q = q;
out.qd = qd;
out.tau = tau;
end

function y = timeGradient(x, dt)
y = zeros(size(x));
for j = 1:size(x, 2)
    y(:, j) = gradient(x(:, j), dt);
end
end

function m = inertiaDiag(q)
m = [0.55 0.48 0.24 0.16 0.12 0.09] + ...
    [0.07 0.05 0.04 0.02 0.015 0.01] .* cos(q).^2;
end

function g = gravityTerm(q)
g = [1.20 0.90 0.35 0.10 0.06 0.04] .* sin(q);
end

function d = dampingTerm(qd)
d = [0.045 0.040 0.030 0.020 0.015 0.012] .* qd;
end

function writeStats(figDir, t, linearCase, splineCase)
mask = t > 0.10 & t < t(end) - 0.10;
j = 3;
linearPeak = max(abs(linearCase.tau(mask, j)));
splinePeak = max(abs(splineCase.tau(mask, j)));
linearRmse = sqrt(mean((linearCase.q(mask, j) - linearCase.qRef(mask, j)).^2));
splineRmse = sqrt(mean((splineCase.q(mask, j) - splineCase.qRef(mask, j)).^2));

fid = fopen(fullfile(figDir, 'stats.txt'), 'w');
fprintf(fid, 'Joint 3 torque peak, linear: %.4f Nm\n', linearPeak);
fprintf(fid, 'Joint 3 torque peak, spline: %.4f Nm\n', splinePeak);
fprintf(fid, 'Peak ratio, linear/spline: %.2f\n', linearPeak / splinePeak);
fprintf(fid, 'Joint 3 position RMSE, linear: %.6f rad\n', linearRmse);
fprintf(fid, 'Joint 3 position RMSE, spline: %.6f rad\n', splineRmse);
fclose(fid);
end

function plotMainFigure(figDir, t, linearCase, splineCase)
j = 3;
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100 100 1200 675]);

subplot(2, 1, 1);
plot(t, linearCase.qRef(:, j), 'Color', [0.85 0.25 0.20], 'LineWidth', 1.4); hold on;
plot(t, linearCase.q(:, j), '--', 'Color', [0.20 0.25 0.85], 'LineWidth', 1.2);
plot(t, splineCase.q(:, j), 'Color', [0.10 0.55 0.30], 'LineWidth', 1.2);
grid on;
xlabel('time (s)');
ylabel('q_3 (rad)');
title('Position tracking looks acceptable');
legend({'linear ref', 'linear actual', 'spline actual'}, 'Location', 'northwest');

subplot(2, 1, 2);
plot(t, linearCase.tau(:, j), 'Color', [0.85 0.25 0.20], 'LineWidth', 1.2); hold on;
plot(t, splineCase.tau(:, j), 'Color', [0.10 0.55 0.30], 'LineWidth', 1.4);
grid on;
xlabel('time (s)');
ylabel('\tau_3 (Nm)');
title('Torque exposes the interpolation problem');
legend({'linear', 'spline'}, 'Location', 'northwest');

safePrint(fig, fullfile(figDir, 'ctc_linear_vs_spline.png'));
close(fig);
end

function plotDerivativeFigure(figDir, t, linearCase, splineCase)
j = 3;
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100 100 1200 675]);

subplot(3, 1, 1);
plot(t, linearCase.qRef(:, j), 'Color', [0.85 0.25 0.20], 'LineWidth', 1.2); hold on;
plot(t, splineCase.qRef(:, j), 'Color', [0.10 0.55 0.30], 'LineWidth', 1.2);
grid on;
ylabel('q_3 (rad)');
title('Reference trajectory derivatives');
legend({'linear', 'spline'}, 'Location', 'northwest');

subplot(3, 1, 2);
plot(t, linearCase.qdRef(:, j), 'Color', [0.85 0.25 0.20], 'LineWidth', 1.2); hold on;
plot(t, splineCase.qdRef(:, j), 'Color', [0.10 0.55 0.30], 'LineWidth', 1.2);
grid on;
ylabel('dq_3 (rad/s)');

subplot(3, 1, 3);
plot(t, linearCase.qddRef(:, j), 'Color', [0.85 0.25 0.20], 'LineWidth', 1.2); hold on;
plot(t, splineCase.qddRef(:, j), 'Color', [0.10 0.55 0.30], 'LineWidth', 1.2);
grid on;
xlabel('time (s)');
ylabel('ddq_3 (rad/s^2)');

safePrint(fig, fullfile(figDir, 'ctc_reference_derivatives.png'));
close(fig);
end

function plotZoomFigure(figDir, t, linearCase, splineCase)
j = 3;
mask = t >= 0.85 & t <= 1.20;
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100 100 1200 675]);

plot(t(mask), linearCase.tau(mask, j), 'Color', [0.85 0.25 0.20], 'LineWidth', 1.6); hold on;
plot(t(mask), splineCase.tau(mask, j), 'Color', [0.10 0.55 0.30], 'LineWidth', 1.6);
grid on;
xlabel('time (s)');
ylabel('\tau_3 (Nm)');
title('Zoom around waypoint interval');
legend({'linear', 'spline'}, 'Location', 'northwest');

safePrint(fig, fullfile(figDir, 'ctc_torque_zoom.png'));
close(fig);
end

function safePrint(fig, filePath)
set(fig, 'PaperPositionMode', 'auto');
print(fig, filePath, '-dpng', '-r200');
end
