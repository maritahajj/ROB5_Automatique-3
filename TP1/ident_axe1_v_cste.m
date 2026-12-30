clear;
clc;
close all;

D = load('releve_vit_cste_axe1.mat');

n = numel(D.t);

%% M3.1 - Verification of assumptions

% Velocity difference
velocityDiff = D.qpfil2 - D.qpfil1;

% Angular deviation from -pi
angleError = atan2( ...
    sin(D.q2-D.q1+pi), ...
    cos(D.q2-D.q1+pi));

figure;

subplot(2,2,1);
plot(D.t,D.q1,'b');
hold on;
plot(D.t,D.q2,'r');
grid on;
xlabel('Time (s)');
ylabel('Position (rad)');
legend('Axis 1','Axis 2');
title('Angular positions');

subplot(2,2,2);
plot(D.t,D.qpfil1,'b');
hold on;
plot(D.t,D.qpfil2,'r--');
grid on;
xlabel('Time (s)');
ylabel('Velocity (rad/s)');
legend('Axis 1','Axis 2');
title('Filtered velocities');

subplot(2,2,3);
plot(D.t,velocityDiff);
yline(0,'k--');
grid on;
xlabel('Time (s)');
ylabel('Velocity difference (rad/s)');
title('Velocity difference');

subplot(2,2,4);
plot(D.t,angleError);
yline(0,'k--');
grid on;
xlabel('Time (s)');
ylabel('Angular error (rad)');
title('Deviation from -pi');

%% Numerical verification

fprintf('Mean velocity difference: %.6f rad/s\n', ...
    mean(velocityDiff));

fprintf('RMS velocity difference: %.6f rad/s\n', ...
    sqrt(mean(velocityDiff.^2)));

fprintf('Mean angular error: %.6f rad\n', ...
    mean(angleError));

fprintf('RMS angular error: %.6f rad\n', ...
    sqrt(mean(angleError.^2)));

%% Detect sequence boundaries

dt = diff(D.t);
Ts = median(dt);

boundaries = find(dt <= 0 | dt > 1.5*Ts);

starts = [1; boundaries+1];
ends = [boundaries; n];

fprintf('\n--- Axis 1 sequences ---\n');

for k = 1:numel(starts)

    idx = starts(k):ends(k);

    fprintf(['Sequence %d: samples %d to %d, ' ...
        'mean velocity = %.4f rad/s\n'], ...
        k,starts(k),ends(k), ...
        mean(D.qpfil1(idx)));
end

figure;
plot(D.qpfil1,'b');
hold on;

for k = 1:numel(boundaries)
    xline(boundaries(k)+0.5,'r--');
end

grid on;
xlabel('Sample index');
ylabel('Velocity (rad/s)');
title('Axis 1 - Detected sequences');

%% M3.3 - Data quality mask

finiteMask = all(isfinite([D.t, D.q1, D.q2, ...
    D.qp1, D.qp2, D.qpfil1, D.qpfil2, ...
    D.i1, D.ifil1]),2);

velocityMask = abs(D.qpfil1) > 1 & ...
    abs(D.qp1) > 1 & ...
    abs(D.qpfil2) > 1 & ...
    abs(D.qp2) > 1;

% Verify experimental assumptions
angleMask = abs(angleError) < 0.1;
equalVelocityMask = abs(velocityDiff) < 0.1;

plateauMask = false(n,1);
edgeMask = false(n,1);

for k = 1:numel(starts)

    idx = starts(k):ends(k);

    vref1 = median(D.qpfil1(idx));
    vref2 = median(D.qpfil2(idx));

    plateauMask(idx) = ...
        abs(D.qpfil1(idx)-vref1) <= 0.05*abs(vref1) & ...
        abs(D.qpfil2(idx)-vref2) <= 0.05*abs(vref2);

    if numel(idx) > 20
        edgeMask(idx(11:end-10)) = true;
    end
end

qualityMask = finiteMask & velocityMask & ...
    plateauMask & edgeMask & ...
    angleMask & equalVelocityMask;

fprintf('\n--- Axis 1 data quality ---\n');
fprintf('Total samples: %d\n',n);
fprintf('Accepted samples: %d\n',sum(qualityMask));
fprintf('Rejected samples: %d\n',sum(~qualityMask));
fprintf('Retention rate: %.2f %%\n', ...
    100*sum(qualityMask)/n);

% Visualize rejected samples
figure;
plot(D.qpfil1,'b');
hold on;

rejected = find(~qualityMask);
plot(rejected,D.qpfil1(rejected),'r.');

grid on;
xlabel('Sample index');
ylabel('Velocity (rad/s)');
legend('Filtered velocity','Rejected samples');
title('Data quality mask - Axis 1');

figure;
plot(D.t,D.i1,'b');
hold on;
plot(D.t,D.ifil1,'r');
grid on;
xlabel('Time (s)');
ylabel('Current (A)');
legend('Raw','Filtered');
title('Axis 1 motor current');

%% Training and validation sets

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

train = train & qualityMask;
valid = valid & qualityMask;

assert(~any(train & valid));

fprintf('Training samples: %d\n',sum(train));
fprintf('Validation samples: %d\n',sum(valid));

%% Identify raw and filtered parameters

Kc1 = 0.0525;
N1 = 20.25;

q = D.q1(:);

velocities = {D.qp1(:), D.qpfil1(:)};
currents = {D.i1(:), D.ifil1(:)};
signalNames = {'Raw','Filtered'};

betas = zeros(4,2);

for k = 1:2

    v = velocities{k};
    current = currents{k};

    % Regression matrix
    Y = [cos(q), sign(v), v, ones(n,1)];

    % Equivalent torque
    u = N1*Kc1*current;

    % Normalization
    X = Y(train,:);
    s = sqrt(sum(X.^2,1));

    assert(all(s > 0));

    Xs = X./s;

    fprintf('\n--- Axis 1: %s ---\n',signalNames{k});
    fprintf('Rank: %d / 4\n',rank(Xs));
    fprintf('Condition number: %.4f\n',cond(Xs));

    disp('Singular values:');
    disp(svd(Xs,0));

    assert(rank(Xs) == 4,'Rank deficient matrix');

    % Least squares
    betas(:,k) = Y(train,:)\u(train);

end

beta1_raw = betas(:,1);
beta1_fil = betas(:,2);

Parameter = {'alpha1';'a1';'b1';'c1'};
Unit = {'Nm';'Nm';'Nm.s/rad';'Nm'};

Results = table(Parameter,beta1_raw,beta1_fil,Unit);

disp(Results);

%% Torque reconstruction and validation

for k = 1:2

    v = velocities{k};
    current = currents{k};

    Y = [cos(q),sign(v),v,ones(n,1)];

    u = N1*Kc1*current;
    uhat = Y*betas(:,k);

    r = u-uhat;

    % Numerical evaluation
    masks = {train,valid};
    setNames = {'Training','Validation'};

    for j = 1:2

        mask = masks{j};

        rv = r(mask);
        uv = u(mask);

        bias = mean(rv);
        RMSE = sqrt(mean(rv.^2));
        MAE = mean(abs(rv));

        SST = sum((uv-mean(uv)).^2);

        R2 = NaN;
        if SST > 0
            R2 = 1-sum(rv.^2)/SST;
        end

        fprintf('\n--- Axis 1: %s / %s ---\n', ...
            signalNames{k},setNames{j});

        fprintf('Samples: %d\n',sum(mask));
        fprintf('Bias: %.6f Nm\n',bias);
        fprintf('RMSE: %.6f Nm\n',RMSE);
        fprintf('MAE: %.6f Nm\n',MAE);
        fprintf('R2: %.6f\n',R2);

    end

    % Diagnostic figures
    figure;

    subplot(2,2,1);

    for j = 1:numel(starts)

        idx = starts(j):ends(j);
        idx = idx(qualityMask(idx));

        plot(D.t(idx),u(idx),'b');
        hold on;
        plot(D.t(idx),uhat(idx),'r');

    end

    grid on;
    xlabel('Time (s)');
    ylabel('Torque (Nm)');
    legend('Measured','Predicted');
    title('Torque reconstruction');

    % Parity plot
    subplot(2,2,2);
    plot(u(valid),uhat(valid),'b.');
    hold on;

    lim = [min([u(valid);uhat(valid)]), ...
           max([u(valid);uhat(valid)])];

    plot(lim,lim,'k--');
    xlim(lim);
    ylim(lim);
    axis square;
    grid on;
    xlabel('Measured torque (Nm)');
    ylabel('Predicted torque (Nm)');
    title('Validation parity plot');

    % Residuals
    subplot(2,2,3);
    plot(D.t(valid),r(valid),'b.');
    yline(0,'k--');
    grid on;
    xlabel('Time (s)');
    ylabel('Residual (Nm)');
    title('Validation residuals');

    % Residual distribution
    subplot(2,2,4);
    histogram(r(valid),'Normalization','pdf');
    grid on;
    xlabel('Residual (Nm)');
    ylabel('Density');
    title('Residual distribution');

    sgtitle(['Axis 1 - ',signalNames{k}]);

end

%% M3.4 - Compare both axes

A2 = load('results_axe2.mat');

beta2_fil = A2.beta2_fil;

Parameter = {'alpha';'a';'b';'c'};

Comparison = table(Parameter,beta1_fil,beta2_fil);

disp(Comparison);

%% Friction comparison

D2 = load('releve_vit_cste_axe2.mat');

v1 = D.qpfil1(qualityMask);
v2 = D2.qpfil2(A2.qualityMask);

f1 = @(v) beta1_fil(2)*sign(v) + ...
    beta1_fil(3)*v + beta1_fil(4);

f2 = @(v) beta2_fil(2)*sign(v) + ...
    beta2_fil(3)*v + beta2_fil(4);

figure;

plot(v1,f1(v1),'b.');
hold on;
plot(v2,f2(v2),'r.');

yline(0,'k--');
xline(0,'k--');

grid on;
xlabel('Velocity (rad/s)');
ylabel('Friction torque (Nm)');
legend('Axis 1','Axis 2');
title('Identified friction models');

%% M3.5 - Save identification results

beta1 = beta1_fil;
beta2 = beta2_fil;

Kc2 = A2.Kc2;
N2 = A2.N2;

train1 = train;
valid1 = valid;
qualityMask1 = qualityMask;

train2 = A2.train;
valid2 = A2.valid;
qualityMask2 = A2.qualityMask;

signalChoice = 'Filtered';

save('results_friction_gravity.mat', ...
    'beta1','beta2', ...
    'beta1_raw','beta1_fil', ...
    'beta2_fil', ...
    'Kc1','Kc2','N1','N2', ...
    'train1','valid1','qualityMask1', ...
    'train2','valid2','qualityMask2', ...
    'signalChoice');

disp('Gravity and friction parameters saved.');
