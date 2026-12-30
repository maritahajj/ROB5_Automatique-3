clear;
clc;
close all;

D = load('releve_mvts_combines.mat');
P = load('results_sequential.mat');

t = D.t(:);
n = numel(t);

train = P.train;
valid = P.valid;

q1 = D.q1(:);
q2 = D.q2(:);

v1 = D.qpfil1(:);
v2 = D.qpfil2(:);

acc1 = D.qppfil1(:);
acc2 = D.qppfil2(:);

delta = q2-q1;

u1 = P.N1*P.Kc1*D.ifil1(:);
u2 = P.N2*P.Kc2*D.ifil2(:);

%% Build the joint regression

Y1 = [cos(q1),sign(v1),v1,ones(n,1)];
Y2 = [cos(q2),sign(v2),v2,ones(n,1)];

d1 = acc2.*cos(delta)-v2.^2.*sin(delta);
d2 = acc1.*cos(delta)+v1.^2.*sin(delta);

W = zeros(2*n,11);
u = zeros(2*n,1);

for k = 1:n

    W(2*k-1,:) = [Y1(k,:),zeros(1,4), ...
                  acc1(k),d1(k),0];

    W(2*k,:) = [zeros(1,4),Y2(k,:), ...
                0,d2(k),acc2(k)];

    u(2*k-1) = u1(k);
    u(2*k) = u2(k);

end

%% Rank and conditioning

rowsTrain = repelem(train(:),2);
rowsValid = repelem(valid(:),2);

X = W(rowsTrain,:);
s = sqrt(sum(X.^2,1));

assert(all(s>0));

Xs = X./s;

fprintf('Rank: %d / 11\n',rank(Xs));
fprintf('Condition number: %.6f\n',cond(Xs));

assert(rank(Xs)==11,'Rank deficient matrix');

%% Joint identification

p = W(rowsTrain,:)\u(rowsTrain);

% Sequential parameters
p_seq = [P.beta1;P.beta2;P.eta];

Parameter = {'alpha1';'a1';'b1';'c1'; ...
             'alpha2';'a2';'b2';'c2'; ...
             'J1';'h';'J2'};

Difference = p-p_seq;

Results = table(Parameter,p_seq,p,Difference, ...
    'VariableNames',{'Parameter','Sequential', ...
                     'Joint','Difference'});

disp(Results);

%% Reconstruct torques

uhat = W*p;

uhat1 = uhat(1:2:end);
uhat2 = uhat(2:2:end);

% Check physical torque decomposition
h = p(10);

g1 = p(1)*cos(q1);
f1 = p(2)*sign(v1)+p(3)*v1+p(4);

g2 = p(5)*cos(q2);
f2 = p(6)*sign(v2)+p(7)*v2+p(8);

inertia1 = p(9)*acc1+h*acc2.*cos(delta);
inertia2 = p(11)*acc2+h*acc1.*cos(delta);

centri1 = -h*v2.^2.*sin(delta);
centri2 =  h*v1.^2.*sin(delta);

check1 = inertia1+centri1+g1+f1;
check2 = inertia2+centri2+g2+f2;

fprintf('Reconstruction error: %.3e Nm\n', ...
    max(abs([uhat1-check1;uhat2-check2])));

%% Compare both methods

measured = {u1,u2};
sequential = {P.uhat1,P.uhat2};
joint = {uhat1,uhat2};

for k = 1:2

    predictions = {sequential{k},joint{k}};
    names = {'Sequential','Joint'};

    masks = {train,valid};
    setNames = {'Training','Validation'};

    for j = 1:2
        for m = 1:2

            mask = masks{m};

            uv = measured{k}(mask);
            pv = predictions{j}(mask);

            r = uv-pv;

            bias = mean(r);
            RMSE = sqrt(mean(r.^2));
            MAE = mean(abs(r));

            SST = sum((uv-mean(uv)).^2);
            R2 = 1-sum(r.^2)/SST;

            fprintf('\nAxis %d - %s / %s\n', ...
                k,names{j},setNames{m});

            fprintf('Samples: %d\n',sum(mask));
            fprintf('Bias: %.6f Nm\n',bias);
            fprintf('RMSE: %.6f Nm\n',RMSE);
            fprintf('MAE: %.6f Nm\n',MAE);
            fprintf('R2: %.6f\n',R2);

        end
    end

    figure;

    subplot(2,1,1);
    plot(t(valid),measured{k}(valid),'b');
    hold on;
    plot(t(valid),sequential{k}(valid),'r--');
    plot(t(valid),joint{k}(valid),'g--');
    grid on;
    xlabel('Time (s)');
    ylabel('Torque (Nm)');
    legend('Measured','Sequential','Joint');
    title('Validation torque comparison');

    subplot(2,1,2);
    plot(t(valid), ...
        measured{k}(valid)-sequential{k}(valid),'r');
    hold on;
    plot(t(valid), ...
        measured{k}(valid)-joint{k}(valid),'g');
    yline(0,'k--');
    grid on;
    xlabel('Time (s)');
    ylabel('Residual (Nm)');
    legend('Sequential','Joint');
    title('Validation residual comparison');

    sgtitle(['Axis ',num2str(k)]);

end

%% Physical consistency

J1 = p(9);
h = p(10);
J2 = p(11);

fprintf('\n--- Physical consistency ---\n');

fprintf('h nonnegative: %d\n',h>=0);

fprintf('Positive definite inertia: %d\n', ...
    J1>0 && J2>0 && J1*J2>h^2);

fprintf('Axis 1 dissipative friction: %d\n', ...
    p(2)>=abs(p(4)) && p(3)>=0);

fprintf('Axis 2 dissipative friction: %d\n', ...
    p(6)>=abs(p(8)) && p(7)>=0);

%% Compare total training squared errors

SSE_seq = sum((u(rowsTrain) ...
    -W(rowsTrain,:)*p_seq).^2);

SSE_joint = sum((u(rowsTrain) ...
    -W(rowsTrain,:)*p).^2);

fprintf('Sequential training SSE: %.6f\n',SSE_seq);
fprintf('Joint training SSE: %.6f\n',SSE_joint);

save('results_joint.mat','p','p_seq', ...
     'train','valid','uhat1','uhat2');

disp('Joint identification completed.');