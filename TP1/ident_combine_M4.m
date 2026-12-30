clear;
clc;
close all;

D = load('releve_mvts_combines.mat');
P = load('results_friction_gravity.mat');

%% Known constants

Kc1 = P.Kc1;
Kc2 = P.Kc2;

N1 = P.N1;
N2 = P.N2;

%% Previously identified parameters

alpha1 = P.beta1(1);
a1 = P.beta1(2);
b1 = P.beta1(3);
c1 = P.beta1(4);

alpha2 = P.beta2(1);
a2 = P.beta2(2);
b2 = P.beta2(3);
c2 = P.beta2(4);

%% Experimental signals

t = D.t(:);
n = numel(t);

q1 = D.q1(:);
q2 = D.q2(:);

v1 = D.qpfil1(:);
v2 = D.qpfil2(:);

acc1 = D.qppfil1(:);
acc2 = D.qppfil2(:);

delta = q2-q1;

% Measured filtered torques
u1 = N1*Kc1*D.ifil1(:);
u2 = N2*Kc2*D.ifil2(:);

% Measured raw torques
u1_raw = N1*Kc1*D.i1(:);
u2_raw = N2*Kc2*D.i2(:);

%% Explore combined movements

figure;

subplot(3,1,1);
plot(t,q1,'b',t,q2,'r');
grid on;
ylabel('Position (rad)');
legend('Axis 1','Axis 2');

subplot(3,1,2);
plot(t,v1,'b',t,v2,'r');
grid on;
ylabel('Velocity (rad/s)');
legend('Axis 1','Axis 2');

subplot(3,1,3);
plot(t,acc1,'b',t,acc2,'r');
grid on;
xlabel('Time (s)');
ylabel('Acceleration (rad/s^2)');
legend('Axis 1','Axis 2');

sgtitle('Combined movements');

%% Data quality

qualityMask = all(isfinite([t,q1,q2,v1,v2, ...
    acc1,acc2,u1,u2,u1_raw,u2_raw]),2);

% Exclude recording edges
qualityMask(1:10) = false;
qualityMask(end-9:end) = false;

%% Training and validation

split = floor(0.65*n);

train = false(n,1);
valid = false(n,1);

train(1:split-10) = true;
valid(split+11:end) = true;

train = train & qualityMask;
valid = valid & qualityMask;

assert(~any(train & valid));

fprintf('Total samples: %d\n',n);
fprintf('Training samples: %d\n',sum(train));
fprintf('Validation samples: %d\n',sum(valid));

figure;
plot(t,v1,'b',t,v2,'r');
hold on;
xline(t(split),'k--','Train / Validation');
grid on;
xlabel('Time (s)');
ylabel('Velocity (rad/s)');
legend('Axis 1','Axis 2');
title('Training and validation separation');

%% Gravity contributions

g1 = alpha1*cos(q1);
g2 = alpha2*cos(q2);

%% Friction contributions

f1 = a1*sign(v1) + b1*v1 + c1;
f2 = a2*sign(v2) + b2*v2 + c2;

%% Construct regression matrix

Z = zeros(2*n,3);
w = zeros(2*n,1);

for k = 1:n

    Z(2*k-1:2*k,:) = ...
        [acc1(k), ...
        acc2(k)*cos(delta(k)) ...
        - v2(k)^2*sin(delta(k)), 0;

        0, acc1(k)*cos(delta(k)) ...
        + v1(k)^2*sin(delta(k)), ...
        acc2(k)];

    w(2*k-1) = u1(k)-g1(k)-f1(k);
    w(2*k)   = u2(k)-g2(k)-f2(k);

end

%% Stacked training and validation masks

rowsTrain = repelem(train(:),2);
rowsValid = repelem(valid(:),2);

%% Rank and conditioning

X = Z(rowsTrain,:);

s = sqrt(sum(X.^2,1));

assert(all(s > 0));

Xs = X./s;

fprintf('\n--- Inertia identification ---\n');
fprintf('Rank: %d / 3\n',rank(Xs));
fprintf('Condition number: %.6f\n',cond(Xs));

disp('Singular values:');
disp(svd(Xs,0));

assert(rank(Xs) == 3,'Rank deficient matrix');

%% Least squares identification

eta = Z(rowsTrain,:)\w(rowsTrain);

J1 = eta(1);
h  = eta(2);
J2 = eta(3);

Parameter = {'J1';'h';'J2'};
Unit = {'kg.m^2';'kg.m^2';'kg.m^2'};

Results = table(Parameter,eta,Unit);

disp(Results);

%% M4.4 - Torque reconstruction

% Inertial contributions
inertia1 = J1*acc1 + h*acc2.*cos(delta);
inertia2 = J2*acc2 + h*acc1.*cos(delta);

% Centrifugal contributions
centri1 = -h*v2.^2.*sin(delta);
centri2 =  h*v1.^2.*sin(delta);

% Total predicted torque
uhat1 = inertia1 + centri1 + g1 + f1;
uhat2 = inertia2 + centri2 + g2 + f2;

%% Verify reconstruction

gf = zeros(2*n,1);
gf(1:2:end) = g1+f1;
gf(2:2:end) = g2+f2;

uhatStack = Z*eta+gf;

uhatCheck = zeros(2*n,1);
uhatCheck(1:2:end) = uhat1;
uhatCheck(2:2:end) = uhat2;

reconstructionError = max(abs(uhatStack-uhatCheck));

fprintf('Reconstruction consistency: %.3e Nm\n', ...
    reconstructionError);

%% Axis 1 - Torque contributions

figure;

plot(t,u1_raw,'Color',[0.75 0.75 0.75]);
hold on;

plot(t,u1,'b','LineWidth',1.5);
plot(t,inertia1,'r');
plot(t,g1,'m');
plot(t,centri1,'k');
plot(t,f1,'g');
plot(t,uhat1,'c--','LineWidth',1.5);

xline(t(split),'k:','Validation split');

grid on;
xlabel('Time (s)');
ylabel('Torque (Nm)');

legend('Raw measured','Filtered measured', ...
    'Inertia','Gravity','Centrifugal', ...
    'Friction','Total model', ...
    'Location','best');

title('Axis 1 - Complete dynamic model');

%% Axis 2 - Torque contributions

figure;

plot(t,u2_raw,'Color',[0.75 0.75 0.75]);
hold on;

plot(t,u2,'b','LineWidth',1.5);
plot(t,inertia2,'r');
plot(t,g2,'m');
plot(t,centri2,'k');
plot(t,f2,'g');
plot(t,uhat2,'c--','LineWidth',1.5);

xline(t(split),'k:','Validation split');

grid on;
xlabel('Time (s)');
ylabel('Torque (Nm)');

legend('Raw measured','Filtered measured', ...
    'Inertia','Gravity','Centrifugal', ...
    'Friction','Total model', ...
    'Location','best');

title('Axis 2 - Complete dynamic model');

%% Physical consistency checks

detM = J1*J2-h^2*cos(delta).^2;

fprintf('\n--- Physical consistency ---\n');

fprintf('J1 positive: %d\n',J1>0);
fprintf('J2 positive: %d\n',J2>0);
fprintf('h nonnegative: %d\n',h>=0);

fprintf('Minimum observed determinant: %.8e\n', ...
    min(detM));

fprintf('Positive definite on observed data: %d\n', ...
    J1>0 && J2>0 && all(detM>0));

fprintf('Positive definite for all configurations: %d\n', ...
    J1>0 && J2>0 && J1*J2>h^2);

figure;
plot(t,detM);
hold on;
yline(0,'r--');
grid on;
xlabel('Time (s)');
ylabel('Determinant (kg^2.m^4)');
title('Inertia matrix - Physical consistency');

%% Residuals

r1 = u1-uhat1;
r2 = u2-uhat2;

%% Numerical evaluation

signals = {u1,u2};
predictions = {uhat1,uhat2};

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

        fprintf('\n--- Axis %d / %s ---\n', ...
            k,setNames{j});

        fprintf('Samples: %d\n',numel(u));
        fprintf('Bias: %.6f Nm\n',bias);
        fprintf('RMSE: %.6f Nm\n',RMSE);
        fprintf('MAE: %.6f Nm\n',MAE);
        fprintf('R2: %.6f\n',R2);

    end
end

%% Save sequential identification

beta1 = P.beta1;
beta2 = P.beta2;

signalChoice = 'Filtered';

save('results_sequential.mat', ...
    'beta1','beta2','eta', ...
    'J1','J2','h', ...
    'Kc1','Kc2','N1','N2', ...
    'train','valid','qualityMask', ...
    'rowsTrain','rowsValid', ...
    'signalChoice', ...
    'uhat1','uhat2','r1','r2');

disp('Complete sequential model saved.');
