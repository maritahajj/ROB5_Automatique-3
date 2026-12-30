clear;
clc;
close all;

D = load('releve_vit_cste_axe2.mat');
load('audit_axe2.mat');

%% Known parameters

Kc2 = 0.0525;
N2 = 4.5;

n = numel(D.t);

%% M2.1 - Training and validation sets

train = false(n,1);
valid = false(n,1);

for k = 1:numel(starts)

    idx = starts(k):ends(k);

    if ismember(k,[3 4])
        valid(idx) = true;
    else
        train(idx) = true;
    end
end

% Apply data quality mask
train = train & qualityMask;
valid = valid & qualityMask;

% Verify that the sets do not overlap
assert(~any(train & valid));

fprintf('Training samples: %d\n', sum(train));
fprintf('Validation samples: %d\n', sum(valid));

%% M2.2 - Raw data identification

q = D.q2(:);
v_raw = D.qp2(:);
i_raw = D.i2(:);

% Regression matrix
Y_raw = [cos(q), sign(v_raw), ...
    v_raw, ones(n,1)];

% Measured equivalent torque
u_raw = N2*Kc2*i_raw;

% Normalize training matrix columns
X = Y_raw(train,:);
s = sqrt(sum(X.^2,1));

assert(all(s > 0));

Xs = X./s;

% Rank and conditioning
fprintf('\n--- Raw data ---\n');
fprintf('Rank: %d / 4\n', rank(Xs));
fprintf('Condition number: %.4f\n', cond(Xs));

disp('Singular values:');
disp(svd(Xs,0));

assert(rank(Xs) == 4, 'Rank deficient matrix');

% Least squares identification
beta2_raw = Y_raw(train,:)\u_raw(train);

disp('Identified raw parameters:');
disp(beta2_raw);

%% M2.3 - Filtered data identification

v_fil = D.qpfil2(:);
i_fil = D.ifil2(:);

% Regression matrix
Y_fil = [cos(q), sign(v_fil), ...
    v_fil, ones(n,1)];

% Measured equivalent torque
u_fil = N2*Kc2*i_fil;

% Normalize training matrix columns
X = Y_fil(train,:);
s = sqrt(sum(X.^2,1));

assert(all(s > 0));

Xs = X./s;

fprintf('\n--- Filtered data ---\n');
fprintf('Rank: %d / 4\n', rank(Xs));
fprintf('Condition number: %.4f\n', cond(Xs));

disp('Singular values:');
disp(svd(Xs,0));

assert(rank(Xs) == 4, 'Rank deficient matrix');

% Least squares identification
beta2_fil = Y_fil(train,:)\u_fil(train);

disp('Identified filtered parameters:');
disp(beta2_fil);

%% Compare identified parameters

Parameter = {'alpha2'; 'a2'; 'b2'; 'c2'};
Unit = {'Nm'; 'Nm'; 'Nm.s/rad'; 'Nm'};

Results = table(Parameter, beta2_raw, ...
    beta2_fil, Unit);

disp(Results);

%% M2.4 - Torque reconstruction

uhat_raw = Y_raw*beta2_raw;
uhat_fil = Y_fil*beta2_fil;

% Residuals
r_raw = u_raw - uhat_raw;
r_fil = u_fil - uhat_fil;

%% Measured versus predicted torque

figure;

% Plot complete sequences separately
for k = 1:numel(starts)

    idx = starts(k):ends(k);
    idx = idx(qualityMask(idx));

    subplot(2,1,1);
    plot(D.t(idx), u_raw(idx), 'b');
    hold on;
    plot(D.t(idx), uhat_raw(idx), 'r', ...
        'LineWidth',1.2);

    subplot(2,1,2);
    plot(D.t(idx), u_fil(idx), 'b');
    hold on;
    plot(D.t(idx), uhat_fil(idx), 'r', ...
        'LineWidth',1.2);
end

subplot(2,1,1);
grid on;
xlabel('Time (s)');
ylabel('Torque (Nm)');
legend('Measured','Predicted');
title('Raw data identification');

subplot(2,1,2);
grid on;
xlabel('Time (s)');
ylabel('Torque (Nm)');
legend('Measured','Predicted');
title('Filtered data identification');

%% Parity plots - Validation data

figure;

lim = [min([u_raw(valid); uhat_raw(valid); ...
    u_fil(valid); uhat_fil(valid)]), ...
    max([u_raw(valid); uhat_raw(valid); ...
    u_fil(valid); uhat_fil(valid)])];

subplot(1,2,1);
plot(u_raw(valid), uhat_raw(valid), 'b.');
hold on;
plot(lim,lim,'k--');
xlim(lim);
ylim(lim);
axis square;
grid on;
xlabel('Measured torque (Nm)');
ylabel('Predicted torque (Nm)');
title('Raw - Validation');

subplot(1,2,2);
plot(u_fil(valid), uhat_fil(valid), 'b.');
hold on;
plot(lim,lim,'k--');
xlim(lim);
ylim(lim);
axis square;
grid on;
xlabel('Measured torque (Nm)');
ylabel('Predicted torque (Nm)');
title('Filtered - Validation');

%% M2.5 - Numerical evaluation

signals = {u_raw, u_fil};
predictions = {uhat_raw, uhat_fil};
signalNames = {'Raw','Filtered'};

masks = {train,valid};
setNames = {'Training','Validation'};

for k = 1:2

    for j = 1:2

        mask = masks{j};

        u = signals{k}(mask);
        uhat = predictions{k}(mask);

        r = u-uhat;

        bias = mean(r);
        RMSE = sqrt(mean(r.^2));
        MAE = mean(abs(r));

        SST = sum((u-mean(u)).^2);
        R2 = NaN;

        if SST > 0
            R2 = 1-sum(r.^2)/SST;
        end

        fprintf('\n--- %s / %s ---\n', ...
            signalNames{k},setNames{j});

        fprintf('Samples: %d\n',numel(u));
        fprintf('Bias: %.6f Nm\n',bias);
        fprintf('RMSE: %.6f Nm\n',RMSE);
        fprintf('MAE: %.6f Nm\n',MAE);
        fprintf('R2: %.6f\n',R2);

    end
end

%% Save axis 2 identification

save('results_axe2.mat', ...
    'beta2_raw','beta2_fil', ...
    'Kc2','N2','train','valid', ...
    'qualityMask','starts','ends');

%% M2.5 - Residual diagnostics

residuals = {r_raw, r_fil};
velocities = {v_raw, v_fil};

for k = 1:2

    r = residuals{k};
    v = velocities{k};

    figure;

    % Residuals versus time
    subplot(2,2,1);

    for j = [3 4]

        idx = starts(j):ends(j);
        idx = idx(valid(idx));

        plot(D.t(idx), r(idx), 'b.');
        hold on;
    end

    yline(0,'k--');
    grid on;
    xlabel('Time (s)');
    ylabel('Residual (Nm)');
    title('Residual versus time');

    % Histogram
    subplot(2,2,2);
    histogram(r(valid), 'Normalization','pdf');
    grid on;
    xlabel('Residual (Nm)');
    ylabel('Density');
    title('Residual distribution');

    % QQ-plot
    subplot(2,2,3);

    rv = r(valid);

    if exist('qqplot','file') == 2

        qqplot(rv);

    else

        nr = numel(rv);
        prob = ((1:nr)'-0.5)/nr;
        z = sqrt(2)*erfinv(2*prob-1);

        plot(z,sort(rv),'b.');
        hold on;

        plot(z,mean(rv)+std(rv)*z,'k--');

        xlabel('Normal quantiles');
        ylabel('Residual quantiles (Nm)');

    end

    grid on;
    title('Normal QQ-plot');

    % Residuals versus velocity
    subplot(2,2,4);
    plot(v(valid),r(valid),'b.');
    hold on;
    yline(0,'k--');
    grid on;
    xlabel('Velocity (rad/s)');
    ylabel('Residual (Nm)');
    title('Residual versus velocity');

    sgtitle(['Axis 2 - ',signalNames{k}, ...
        ' validation diagnostics']);

end

%% Locate the largest validation errors

validIdx = find(valid);

for k = 1:2

    r = residuals{k};
    v = velocities{k};

    [maxError, localIdx] = max(abs(r(valid)));

    idx = validIdx(localIdx);

    fprintf('\n--- Largest error: %s ---\n', ...
        signalNames{k});

    fprintf('Absolute error: %.6f Nm\n',maxError);
    fprintf('Signed residual: %.6f Nm\n',r(idx));
    fprintf('Sample: %d\n',idx);
    fprintf('Time: %.6f s\n',D.t(idx));
    fprintf('Position: %.6f rad\n',q(idx));
    fprintf('Velocity: %.6f rad/s\n',v(idx));

end