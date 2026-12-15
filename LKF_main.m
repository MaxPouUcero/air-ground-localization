
% Author: Victor Turpin Aguayo and Max Pou Ucero
% ASEN 5044 - 11/28/2026

%% Nominal trajectory and linearized DT matrices

diagEntries = zeros(1,6);
for i = 1:6
    diagEntries(i) = (0.25 * ( max(x_nl(i,:)) - mean(x_nl(i,:)) ) ) ^ 2;
end
P0 = diag(diagEntries);
xNom = zeros(nStates ,nTime);
yNom = zeros(nMeas ,nTime);
xNom(: ,1) = x0_bar;

F = zeros(nStates ,nStates ,nTime -1);
G = zeros(nStates ,4,nTime -1);
Omega = zeros(nStates ,nStates ,nTime -1);
H = zeros(nMeas ,nStates ,nTime);

for k = 1:nTime -1
    xNom(:,k+1) = f(xNom(:,k),zeros(nStates ,1));

    A = A_fun(xNom(:,k));
    B = B_fun(xNom(:,k));

    % Forward Euler approximations
    F(:,:,k) = eye(nStates) + Dt*A;
    G(:,:,k) = Dt*B; % Calculated for completeness , but we don 't use it
    Omega(:,:,k) = Dt*eye(nStates);
end

for k = 1: nTime
    H(:,:,k) = H_fun(xNom(:,k));
    yNom(:,k) = measurement(xNom(:,k));
end

%% Monte Carlo truth simulations
% Each ensemble uses Qtrue and Rtrue , independently of the filter 's QKF.
% Every QKF candidate within an ensemble receives EXACTLY the same data.

[xTrue_tune ,yMeas_tune] = simulateTruth( ...
    x0_bar ,dx0 ,P0 ,Qtrue ,Rtrue ,nMC ,nTime ,f ,3101);

[xTrue_val ,yMeas_val] = simulateTruth( ...
    x0_bar ,dx0 ,P0 ,Qtrue ,Rtrue ,nMC ,nTime ,f ,3102);

%% Run the LKF with different assumptions about process noise

NEES_tune = nan(nMC ,nTime ,nCases);
NIS_tune = nan(nMC ,nTime ,nCases);
NEES_val = nan(nMC ,nTime ,nCases);
NIS_val = nan(nMC ,nTime ,nCases);

xEst_val = zeros(nStates ,nTime ,nMC ,nCases);
stateError_val = zeros(nStates ,nTime ,nMC ,nCases);
P_val = zeros(nStates ,nStates ,nTime ,nCases);

RMSE_tune = zeros(nStates ,nCases);
RMSE_val = zeros(nStates ,nCases);
positionRMSE_tune = zeros(nCases ,1);
positionRMSE_val = zeros(nCases ,1);

for j = 1: nCases
    QKF = Qscales(j)*Qtrue;

    % Tuning: only retain statistical tests and RMSE summaries.
    [NEES_tune(:,:,j),NIS_tune(:,:,j) ,~,errortune ,~] = ...
        LKF(xTrue_tune ,yMeas_tune ,xNom ,yNom ,F,H,Omega ,dx0 ,P0 ,QKF ,Rtrue);

    % Validation: retain all state estimates for later plotting.
    [NEES_val(:,:,j),NIS_val(:,:,j),xEst_val(:,:,:,j), ...
        stateError_val(:,:,:,j),P_val(:,:,:,j)] = ...
        LKF(xTrue_val ,yMeas_val ,xNom ,yNom ,F,H,Omega ,dx0 ,P0 ,QKF ,Rtrue);

    % RMSE for each state(averaged over time and Monte Carlo runs).
    errorVal = stateError_val(:,:,:,j);
    RMSE_tune(:,j) = sqrt(mean(reshape(errortune(:,2:end ,:).^2, nStates ,[]),2));
    RMSE_val(:,j) = sqrt(mean(reshape(errorVal(:,2:end ,:).^2, nStates ,[]),2));

    errorPositiontune = errortune([1 2 4 5],2:end ,:);
    errorPositionVal = errorVal([1 2 4 5],2:end ,:);
    positionRMSE_tune(j) = sqrt(mean( errorPositiontune(:) .^2));
    positionRMSE_val(j) = sqrt(mean( errorPositionVal(:) .^2));
end

%% Chi -square confidence intervals

NEESbounds = chiBounds(nStates*nMC ,alpha)/nMC;
NISbounds = chiBounds(nMeas*nMC ,alpha)/nMC;

%% Save everything needed to plot results without running the simulation

save('LKF_results.mat', ...
    't','Qscales','xNom','yNom','xTrue_val','yMeas_val','xEst_val', ...
    'stateError_val','P_val', 'NEES_tune','NIS_tune','NEES_val','NIS_val',...
    'NEESbounds','NISbounds','-v7.3');

%% Local function

function [NEES ,NIS ,xEst ,stateError ,P_history] = LKF(xTrue ,yMeasured ,xNom ,yNom ,F,H,Omega ,dx0 ,P0 ,QKF ,R)
% All Monte Carlo runs share the same nominal trajectory and covariance.

    nStates = size(xTrue ,1);
    nTime = size(xTrue ,2);
    nMC = size(xTrue ,3);
    nMeas = size(yMeasured ,1);

    NEES = nan(nMC ,nTime);
    NIS = nan(nMC ,nTime);
    xEst = zeros(nStates ,nTime ,nMC);
    stateError = zeros(nStates ,nTime ,nMC);
    P_history = zeros(nStates ,nStates ,nTime);

    dx = repmat(dx0 ,1,nMC);
    P = P0;

    for k = 1: nTime
        if k > 1
            % Prediction of perturbation and covariance.
            Fk = F(:,:,k-1);
            Omega_k = Omega(:,:,k-1);

            dx = Fk*dx;
            P = Fk*P*Fk' + Omega_k*QKF*Omega_k';

            % Prior measurement prediction:
            Hk = H(:,:,k);
            yk = reshape(yMeasured(:,k,:),nMeas ,nMC);
            innovation = yk -yNom(:,k)-Hk*dx;
            innovation([1 3],:) = wrapAngle(innovation([1 3],:));

            S = Hk*P*Hk'+R;

            % NIS: innovation ' * inv(S) * innovation.
            LS = chol(S,'lower');
            whitenedInnovation = LS\innovation;
            NIS(:,k) = sum( whitenedInnovation .^2 ,1)';

            % Measurement update and covariance update.
            K = (P*Hk')/S;
            dx = dx+K*innovation;

            P = (eye(nStates)-K*Hk)*P;
        end

        % Full state = nominal state + estimated perturbation.
        xHat = xNom(:,k)+dx;
        error = reshape(xTrue(:,k,:),nStates ,nMC)-xHat;
        error([3 6],:) = wrapAngle(error([3 6],:));

        % NEES: error ' * inv(P+) * error.
        LP = chol(P,'lower');
        whitenedError = LP\error;
        NEES(:,k) = sum(whitenedError .^2 ,1)';

        xEst(:,k,:) = reshape(xHat ,nStates ,1,nMC);
        stateError(:,k,:) = reshape(error ,nStates ,1,nMC);
        P_history(:,:,k) = P;
    end
end
