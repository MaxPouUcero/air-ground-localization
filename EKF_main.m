
% Author: Victor Turpin Aguayo and Max Pou Ucero
% ASEN 5044 - 11/28/2026

%% Nominal trajectory for TMT and reference plots

diagEntries = zeros(1,6);
for i = 1:6
    diagEntries(i) = (0.25 * ( max(x_nl(i,:)) - mean(x_nl(i,:)) ) ) ^ 2;
end
P0 = diag(diagEntries);
xNom = zeros(nStates ,nTime);
yNom = zeros(nMeas ,nTime);
xNom(: ,1) = x0_bar;

for k = 1:nTime -1
    xNom(:,k+1) = f(xNom(:,k),zeros(nStates ,1));
end
for k = 1: nTime
    yNom(:,k) = measurement(xNom(:,k));
end

%% Monte Carlo truth simulations
% Each ensemble uses Qtrue and Rtrue , independently of the filter 's QKF.
% Every QKF candidate within an ensemble receives EXACTLY the same data.

[xTrue_tune ,yMeas_tune] = simulateTruth( ...
    x0_bar ,dx0 ,P0 ,Qtrue ,Rtrue ,nMC ,nTime ,f ,3101);

[xTrue_val ,yMeas_val] = simulateTruth( ...
    x0_bar ,dx0 ,P0 ,Qtrue ,Rtrue ,nMC ,nTime ,f ,3102);

%% Run the EKF using different assumptions about process noise

NEES_tune = nan(nMC ,nTime ,nCases);
NIS_tune = nan(nMC ,nTime ,nCases);
NEES_val = nan(nMC ,nTime ,nCases);
NIS_val = nan(nMC ,nTime ,nCases);

xEst_val = zeros(nStates ,nTime ,nMC ,nCases);
stateError_val = zeros(nStates ,nTime ,nMC ,nCases);
P_val = zeros(nStates ,nStates ,nTime ,nMC ,nCases);

RMSE_tune = zeros(nStates ,nCases);
RMSE_val = zeros(nStates ,nCases);
positionRMSE_tune = zeros(nCases ,1);
positionRMSE_val = zeros(nCases ,1);

for j = 1: nCases
    QKF = Qscales(j)*Qtrue;

    % Tuning: only retain statistical tests and RMSE summaries.
    [NEES_tune(:,:,j),NIS_tune(:,:,j) ,~,errortune ,~] = ...
        EKF(xTrue_tune ,yMeas_tune ,x0_bar ,dx0 ,A_fun ,f,P0 ,QKF ,Rtrue ,Dt);

    % Validation: retain all state estimates for later plotting.
    [NEES_val(:,:,j),NIS_val(:,:,j),xEst_val(:,:,:,j), ...
        stateError_val(:,:,:,j),P_val(:,:,:,:,j)] = ...
        EKF(xTrue_val ,yMeas_val ,x0_bar ,dx0 ,A_fun ,f,P0 ,QKF ,Rtrue ,Dt);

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

save('EKF_results.mat', ...
    't','Qscales','xNom','yNom','xTrue_val','yMeas_val','xEst_val', ...
    'stateError_val','P_val', 'NEES_tune','NIS_tune','NEES_val','NIS_val',...
    'NEESbounds','NISbounds','-v7.3');

%% Local function

function [NEES ,NIS ,xEst ,stateError ,P_history] = EKF(xTrue ,yMeasured ,x0_nom,dx0 ,A_fun ,f,P0 ,QKF ,R,dt)
% Each MC run has its own estimated state , Jacobians , and covariancehistory
% The simulated truth and sensor data are identical to the supplied to LKF.

    nStates = size(xTrue ,1);
    nTime = size(xTrue ,2);
    nMC = size(xTrue ,3);

    NEES = nan(nMC ,nTime);
    NIS = nan(nMC ,nTime);
    xEst = zeros(nStates ,nTime ,nMC);
    stateError = zeros(nStates ,nTime ,nMC);
    P_history = zeros(nStates ,nStates ,nTime ,nMC);

   for i = 1:nMC
        % All Monte Carlo runs have the same initial filter conditions
        xHat = x0_nom + dx0;
        P = P0;

        for k = 1: nTime
            if k > 1

                A = A_fun(xHat);
                Fk = eye(nStates) + dt*A;
                Omega_k = dt*eye(nStates);

                % Predict the FULL state using the nonlinear dynamics.
                xHat = f(xHat ,zeros(nStates ,1));
                P = Fk*P*Fk' + Omega_k*QKF*Omega_k';

                % Nonlinear measurement prediction
                Hk = H_fun(xHat);
                yPred = measurement(xHat);
                yk = yMeasured(:,k,i);
                innovation = yk - yPred;
                innovation([1 3]) = wrapAngle(innovation([1 3]));

                S = Hk*P*Hk' + R;

                % NIS(prior innovation and prior covariance)
                LS = chol(S,'lower');
                whitenedInnovation = LS\innovation;
                NIS(i,k) = sum( whitenedInnovation .^2);

                % Measurement correction
                K = (P*Hk')/S;
                xHat = xHat + K*innovation;

                P = (eye(nStates)-K*Hk) * P;
            end

            % NEES(posterior error and covariance)
            error = xTrue(:,k,i)-xHat;
            error([3 6]) = wrapAngle(error([3 6]));

            LP = chol(P,'lower');
            whitenedError = LP\error;
            NEES(i,k) = sum(whitenedError .^2);

            xEst(:,k,i) = xHat;
            stateError(:,k,i) = error;
            P_history(:,:,k,i) = P;
        end
    end
end
