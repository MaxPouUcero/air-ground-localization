function [xTrue ,yMeasured] = simulateTruth(x0_nom ,dx0 ,P0 ,Qtrue ,Rtrue ,nMC ,nTime ,f,seed)

    % Nonlinear Truth Model Testing(TMT), independent of the KF
    rng(seed);
    nStates = length(x0_nom);
    nMeas = size(Rtrue ,1);

    xTrue = zeros(nStates ,nTime ,nMC);
    yMeasured = nan(nMeas ,nTime ,nMC);

    L0 = chol(P0 ,'lower');
    LQ = chol(Qtrue ,'lower');
    LR = chol(Rtrue ,'lower');

    x = x0_nom+dx0+L0*randn(nStates ,nMC);
    xTrue(:,1,:) = reshape(x,nStates ,1,nMC);

    for k = 2: nTime
        w = LQ*randn(nStates ,nMC);
        x = f(x,w);
        y = measurement(x)+LR*randn(nMeas ,nMC);

        xTrue(:,k,:) = reshape(x,nStates ,1,nMC);
        yMeasured(:,k,:) = reshape(y,nMeas ,1,nMC);
    end
end
