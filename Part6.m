% Author: Victor Turpin Aguayo
% ASEN 5044 - 12/03/2026 - Part 6

%%

Qscale_LKF = 1;
Qscale_EKF = 1;
Q_LKF = Qscale_LKF*Qtrue;
Q_EKF = Qscale_EKF*Qtrue;

diagEntries = zeros(1,6);
for i = 1:6
    diagEntries(i) = (0.25 * ( max(x_nl(i,:)) - mean(x_nl(i,:)) ) ) ^ 2;
end
P0 = diag(diagEntries);
xNom = zeros(nStates ,nTime);
yNom = zeros(nMeas ,nTime);
xNom(: ,1) = x0_bar;
F_LKF = zeros(nStates ,nStates ,nTime -1);
H_LKF = zeros(nMeas ,nStates ,nTime);
Omega_LKF = zeros(nStates ,nStates ,nTime -1);

for k = 1:nTime -1
    xNom(:,k+1) = f(xNom(:,k),zeros(nStates ,1));
    A = A_fun(xNom(:,k));

    % Forward Euler approximations
    F_LKF(:,:,k) = eye(nStates) + Dt*A;
    Omega_LKF(:,:,k) = Dt*eye(nStates);
end
xNom([3 ,6] ,:) = wrapAngle(xNom([3 ,6] ,:));

for k = 1: nTime
    H_LKF(:,:,k) = H_fun(xNom(:,k));
    yNom(:,k) = measurement(xNom(:,k));
end
yNom([1 ,3] ,:) = wrapAngle(yNom([1 ,3] ,:));

%% Runnning the filter

[xEst_LKF ,P_LKF ,yPred_LKF ,NIS_LKF] = LKF(ytrue ,xNom ,yNom ,F_LKF ,Omega_LKF ,H_LKF ,dx0 ,P0 ,Q_LKF ,Rtrue);
xEst_LKF([3 ,6] ,:) = wrapAngle(xEst_LKF([3 ,6] ,:));
yPred_LKF([1 ,3] ,:) = wrapAngle(yPred_LKF([1 ,3] ,:));

xHat0 = x0_bar + dx0;
[xEst_EKF ,P_EKF ,yPred_EKF ,NIS_EKF] = EKF(ytrue ,xHat0 ,P0 ,Q_EKF ,Rtrue ,Dt ,f,A_fun);
xEst_EKF([3 ,6] ,:) = wrapAngle(xEst_EKF([3 ,6] ,:));
yPred_EKF([1 ,3] ,:) = wrapAngle(yPred_EKF([1 ,3] ,:));

NISbounds_P6 = chiBounds(nMeas ,alpha);

%% Local Functions
function [xEst ,P_history ,yPred ,NIS] = LKF(yMeasured ,xNom ,yNom ,F,Omega ,H,dx0 ,P0 ,QKF ,R)
% All Monte Carlo runs share the same nominal trajectory and covariance.

    nStates = size(xNom ,1);
    nMeas = size(yMeasured ,1);
    nTime = size(yMeasured ,2);

    xEst = nan(nStates ,nTime);
    P_history = nan(nStates ,nStates ,nTime);
    yPred = nan(nMeas ,nTime);
    NIS = nan(1,nTime);

    dxHat = dx0;
    P = P0;

    for k = 1: nTime
        if k > 1
            % Prediction of perturbation and covariance
            Fk = F(:,:,k-1);
            Omega_k = Omega(:,:,k-1);

            dxHat = Fk*dxHat;
            P = Fk*P*Fk' + Omega_k*QKF*Omega_k';

            % Prior measurement prediction
            Hk = H(:,:,k);
            yPred(:,k) = yNom(:,k)+Hk*dxHat;

            yk = yMeasured(:,k);
            innovation = yk -yPred(:,k);
            innovation([1 3],:) = wrapAngle(innovation([1 3],:));

            S = Hk*P*Hk'+R;

            % NIS: innovation ' * inv(S) * innovation
            LS = chol(S,'lower');
            whitenedInnovation = LS\innovation;
            NIS(:,k) = sum( whitenedInnovation .^2 ,1)';

            % Measurement and covariance update.
            K = (P*Hk')/S;
            dxHat = dxHat+K*innovation;

            P = (eye(nStates)-K*Hk)*P;
        end

        % Full state
        xEst(:,k) = xNom(:,k) + dxHat;
        P_history(:,:,k) = P;
    end
end

function [xEst ,P_history ,yPred ,NIS] = EKF(yMeasured ,xHat0 ,P0 ,QKF ,R,Dt ,f,A_fun)

    nStates = numel(xHat0);
    nMeas = size(yMeasured ,1);
    nTime = size(yMeasured ,2);

    xEst = nan(nStates ,nTime);
    P_history = nan(nStates ,nStates ,nTime);
    yPred = nan(nMeas ,nTime);
    NIS = nan(1,nTime);

    xHat = xHat0;
    P = P0;

    for k = 1: nTime
        if k > 1

            A = A_fun(xHat);
            Fk = eye(nStates) + Dt*A;
            Omega_k = Dt*eye(nStates);

            % Predict the full state using the nonlinear dynamics.
            xHat = f(xHat ,zeros(nStates ,1));
            P = Fk*P*Fk' + Omega_k*QKF*Omega_k';

            % Nonlinear measurement prediction
            Hk = H_fun(xHat);
            yPred(:,k) = measurement(xHat);
            yk = yMeasured(:,k);
            innovation = yk - yPred(:,k);
            innovation([1 3]) = wrapAngle(innovation([1 3]));

            S = Hk*P*Hk' + R;

            % NIS(prior innovation and prior covariance)
            LS = chol(S,'lower');
            whitenedInnovation = LS\innovation;
            NIS(k) = sum( whitenedInnovation .^2);

            % Measurement correction
            K = (P*Hk')/S;
            xHat = xHat + K*innovation;

            P = (eye(nStates)-K*Hk) * P;
        end

        xEst(:,k) = xHat;
        P_history(:,:,k) = P;
    end
end
