% Author: Victor Turpin Aguayo
% ASEN 5044 - 12/02/2026
clear; clc; close all;

% Run this file to obtain plots for each different part of the assignment.
% We can choose what part to run/plot by setting them to true/false in the
% options. Part1 neeeds to be run to get data for filters ' P0

%% Initialize

Data; % Load general data
Part1;

% Options
plotPart1 = true;
runLKF = true;
runEKF = true;
runPart6 = true;

if runLKF
  LKF_main;
end
if runEKF
  EKF_main;
end
if runPart6
    Part6;
end

%% Part1 plots
if plotPart1
        % States vs. Time , Full Nonlinear Dynamics Simulation
        figure('Name','NonLinear states');
        tiledlayout(6,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:6
            nexttile; hold on;
            plot(t_nl ,x_nl(i,:),'LineWidth',1)
            ylabel(stateNames{i},'Interpreter','latex')
            grid on;
            if i==6
                xlabel('Time(s)');
            end
            if i~=6
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle('States vs. Time, Full Nonlinear Dynamics Simulation')

        % Full Nonlinear Model Data Simulation
        figure('Name','NonLinear Output');
        tiledlayout(5,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:5
            nexttile; hold on;
            plot(t_nl ,y_nl(i,:),'LineWidth',1)
            ylabel(measNames{i},'Interpreter','latex')
            grid on;
            if i==5
                xlabel('Time(s)');
            end
            if i~=5
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle('Full Nonlinear Model Data Simulation')

        % States vs. Time , Linearized Approximate Dynamics Simulation
        figure('Name','Linear states');
        tiledlayout(6,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:6
            nexttile; hold on;
            plot(t,x_lin(i,:),'LineWidth',1)
            ylabel(stateNames{i},'Interpreter','latex')
            grid on;
            if i==6
                xlabel('Time(s)');
            end
            if i~=6
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle('States vs. Time, Linearized Approximate Dynamics Simulation')

        % Linearized approx perturbations vs. Time
        figure('Name','Linear perturb');
        tiledlayout(6,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:6
            nexttile; hold on;
            plot(t,dx_lin(i,:),'LineWidth',1)
            ylabel(['\delta ' extractAfter(stateNames{i}, 1)], 'Interpreter', 'latex')
            grid on;
            if i==6
                xlabel('Time(s)');
            end
            if i~=6
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle('Linearized approx perturbations vs. Time')

        % Approximate Linearized Model Data Simulation
        figure('Name','Linear outputs');
        tiledlayout(5,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:5
            nexttile; hold on;
            plot(t,y_lin(i,:),'LineWidth',1)
            ylabel(measNames{i},'Interpreter','latex')
            grid on;
            if i==5
                xlabel('Time(s)');
            end
            if i~=5
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle('Approximate Linearized Model Data Simulation')
end

%% LKF plots
if runLKF
        % Can change caseIndex and runIndex
        load('LKF_results.mat');
        caseIndex = 2; % Qscales(2) = 1: the filter uses QKF = Qtrue

        % We choose a "typical" run: its position RMSE is closest to themedian
        % position RMSE among the nMC validation runs for the selected QKF.
        positionError = stateError_val([1 2 4 5],2:end ,:, caseIndex);
        runRMSE = squeeze(sqrt(mean(mean(positionError .^2 ,1) ,2)));
        [~, runIndex] = min(abs(runRMSE -median(runRMSE)));

        % To view a specific run , uncomment and edit the next line
        % runIndex = 1;

        xTrue = xTrue_val(:,:, runIndex);
        xTrue([3 ,6] ,:) = wrapAngle(xTrue([3 ,6] ,:));
        xHat = xEst_val(:,:,runIndex ,caseIndex);
        xHat([3 ,6] ,:) = wrapAngle(xHat([3 ,6] ,:));
        xNom([3 ,6] ,:) = wrapAngle(xNom([3 ,6] ,:));
        error = stateError_val(:,:,runIndex ,caseIndex);
        yMeasured = yMeas_val(:,:, runIndex);
        yMeasured([1 ,3] ,:) = wrapAngle(yMeasured([1 ,3] ,:));
        yNom([1 ,3] ,:) = wrapAngle(yNom([1 ,3] ,:));
        P = P_val(:,:,:, caseIndex);

        fprintf('Plotting validation run %d, Q_{KF} = %g * Q_{true}.\n',runIndex ,Qscales(caseIndex));

        % True states , estimated states , and nominal trajectory
        figure('Name','LKF states');
        tiledlayout(6,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:6
            nexttile; hold on;
            plot(t,xTrue(i,:),'k','LineWidth' ,1.1);
            plot(t,xHat(i,:),'r--','LineWidth' ,1.2);
            plot(t,xNom(i,:),'b:','LineWidth' ,1.2);
            ylabel(stateNames{i},'Interpreter','latex')
            grid on;
            if i == 4
                legend('True state','LKF estimate','Nominal state','Location','best');
            end
            if i==6
                xlabel('Time(s)');
            end
            if i~=6
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle(sprintf('Validation run %d: states(Q_{KF} = %g Q_{true})', runIndex ,Qscales(caseIndex)));

        % Noisy measured data and noiseless nominal measurements
        figure('Name','LKF measurements');
        tiledlayout(5,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:5
            nexttile; hold on;
            plot(t(2: end),yMeasured(i,2: end),'k.','MarkerSize' ,4);
            plot(t,yNom(i,:),'b--','LineWidth' ,1.1);
            ylabel(measNames{i},'Interpreter','latex')
            grid on;
            if i == 4
                legend('Noisy measurement','Nominal measurement','Location','north');
            end
            if i == 5
                xlabel('Time(s)');
            end
            if i~=5
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle(sprintf('Validation run %d: sensor measurements',runIndex));

        % State estimation errors and predicted +/- 2 sigma
        figure('Name','LKF state errors');
        tiledlayout(6,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:6
            nexttile; hold on;
            sigma2 = 2* sqrt(squeeze(P(i,i,:)))';
            plot(t,error(i,:),'k','LineWidth' ,1.1);
            plot(t,sigma2 ,'r--','LineWidth' ,1.1);
            plot(t,-sigma2 ,'r--','LineWidth' ,1.1);
            ylabel(['Error ' stateNames{i}],'Interpreter','latex')
            grid on;
            if i == 1
                legend('Error','+2 \sigma','-2 \sigma','Location','northeast');
            end
            if i == 6
                xlabel('Time(s)');
            end
            if i~=6
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle(sprintf('Validation run %d: estimation errors',runIndex));

        % NEES consistency(all runs + comparison of five QKF values)
        figure('Name','LKF NEES');
        tiledlayout(2,1,'Padding', 'compact', 'TileSpacing', 'tight');

        % Individual MC runs for the selected candidate
        nexttile; hold on;
        nees = NEES_val(:,:, caseIndex);
        plot(t(2: end),nees(:,2: end)','Color' ,[0.8 0.8 0.8],'HandleVisibility','off');
        plot(t(2: end),mean(nees(:,2: end) ,1),'b','LineWidth' ,1.6,'DisplayName','Ensemble average');
        yline(NEESbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NEESbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(6,'k-.','LineWidth',1,'DisplayName','Expected NEES = 6');
        set(gca ,'YScale','log');
        title(sprintf('Individual NEES: Q_{KF} = %g Q_{true}',Qscales(caseIndex)));
        xlabel('Time(s)'); ylabel('NEES'); grid on;
        legend('Location','eastoutside');

        % Ensemble averages for all candidates using the SAME validationdata.
        nexttile; hold on;
        colors = [lines(length(Qscales)) 0.65* ones(length(Qscales) ,1)];
        for j = 1: length(Qscales)
            plot(t(2: end),mean(NEES_val(:,2:end ,j) ,1), ...
                'Color',colors(j,:),'LineWidth' ,1.3, ...
                'DisplayName',sprintf('Q_{KF} = %g Q_{true}',Qscales(j)));
        end
        yline(NEESbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NEESbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(6,'k-.','LineWidth',1,'DisplayName','Expected NEES = 6');
        set(gca ,'YScale','log');
        title('Validation: average NEES for every candidate');
        xlabel('Time(s)'); ylabel('Average NEES'); grid on;
        legend('Location','eastoutside');

        % NIS consistency(all runs + comparison of five QKF values)
        % Same setup as NEES plots
        figure('Name','LKF NIS');
        tiledlayout(2,1,'Padding', 'compact', 'TileSpacing', 'tight');

        nexttile; hold on;
        nis = NIS_val(:,:, caseIndex);
        plot(t(2: end),nis(:,2: end)','Color' ,[0.8 0.8 0.8],'HandleVisibility','off');
        plot(t(2: end),mean(nis(:,2: end) ,1),'b','LineWidth' ,1.6,'DisplayName','Ensemble average');
        yline(NISbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NISbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(5,'k-.','LineWidth',1,'DisplayName','Expected NIS = 5');
        title(sprintf('Individual NIS: Q_{KF} = %g Q_{true}',Qscales(caseIndex)));
        xlabel('Time(s)'); ylabel('NIS'); grid on;
        legend('Location','eastoutside');

        nexttile; hold on;
        for j = 1: length(Qscales)
            plot(t(2: end),mean(NIS_val(:,2:end ,j) ,1), ...
                'Color',colors(j,:),'LineWidth' ,1.3, ...
                'DisplayName',sprintf('Q_{KF} = %g Q_{true}',Qscales(j)));
        end
        yline(NISbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NISbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(5,'k-.','LineWidth',1,'DisplayName','Expected NIS = 5');
        title('Validation: average NIS for every candidate');
        xlabel('Time(s)'); ylabel('Average NIS'); grid on;
        legend('Location','eastoutside');

        % Tuning vs. validation averages for the selected candidate
        % Useful to check whether a tuning choice affects performance
        figure('Name','LKF tuning vs validation');
        tiledlayout(2,1,'Padding', 'compact', 'TileSpacing', 'tight');

        nexttile; hold on;
        plot(t(2: end),mean(NEES_tune(:,2:end ,caseIndex) ,1),'k-', ...
            'LineWidth' ,1.3,'DisplayName','Tuning');
        plot(t(2: end),mean(NEES_val(:,2:end ,caseIndex) ,1),'b--', ...
            'LineWidth' ,1.3,'DisplayName','Validation');
        yline(NEESbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NEESbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(6,'k-.','LineWidth',1,'HandleVisibility','off');
        set(gca ,'YScale','log');
        title('NEES: tuning vs validation');
        xlabel('Time(s)'); ylabel('Average NEES'); grid on;
        legend('Location','eastoutside');

        nexttile; hold on;
        plot(t(2: end),mean(NIS_tune(:,2:end ,caseIndex) ,1),'k-', ...
            'LineWidth' ,1.3,'DisplayName','Tuning');
        plot(t(2: end),mean(NIS_val(:,2:end ,caseIndex) ,1),'b--', ...
            'LineWidth' ,1.3,'DisplayName','Validation');
        yline(NISbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NISbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(5,'k-.','LineWidth',1,'HandleVisibility','off');
        title('NIS: tuning vs validation');
        xlabel('Time(s)'); ylabel('Average NIS'); grid on;
        legend('Location','eastoutside');
end

%% EKF plots
if runEKF
        % Can change caseIndex and runIndex
        load('EKF_results.mat');
        caseIndex = 2; % Qscales(2) = 1: the filter uses QKF = Qtrue

        % We choose a "typical" run: its position RMSE is closest to themedian
        % position RMSE among the nMC validation runs for the selected QKF
        positionError = stateError_val([1 2 4 5],2:end ,:, caseIndex);
        runRMSE = squeeze(sqrt(mean(mean(positionError .^2 ,1) ,2)));
        [~, runIndex] = min(abs(runRMSE -median(runRMSE)));

        % To view a specific run , uncomment and edit the next line:
        % runIndex = 1;

        xTrue = xTrue_val(:,:, runIndex);
        xTrue([3 ,6] ,:) = wrapAngle(xTrue([3 ,6] ,:));
        xHat = xEst_val(:,:,runIndex ,caseIndex);
        xHat([3 ,6] ,:) = wrapAngle(xHat([3 ,6] ,:));
        xNom([3 ,6] ,:) = wrapAngle(xNom([3 ,6] ,:));
        error = stateError_val(:,:,runIndex ,caseIndex);
        yMeasured = yMeas_val(:,:, runIndex);
        yMeasured([1 ,3] ,:) = wrapAngle(yMeasured([1 ,3] ,:));
        yNom([1 ,3] ,:) = wrapAngle(yNom([1 ,3] ,:));
        P = P_val(:,:,:, runIndex ,caseIndex);

        fprintf('Plotting validation run %d, Q_{KF} = %g * Q_{true}.\n',runIndex ,Qscales(caseIndex));

        % True states , estimated states , and nominal trajectory
        figure('Name','EKF states');
        tiledlayout(6,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:6
            nexttile; hold on;
            plot(t,xTrue(i,:),'k','LineWidth' ,1.1);
            plot(t,xHat(i,:),'r--','LineWidth' ,1.2);
            plot(t,xNom(i,:),'b:','LineWidth' ,1.2);
            ylabel(stateNames{i},'Interpreter','latex')
            grid on;
            if i == 4
                legend('True state','EKF estimate','Nominal state','Location','best');
            end
            if i==6
                xlabel('Time(s)');
            end
            if i~=6
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle(sprintf('Validation run %d: states(Q_{KF} = %g Q_{true})', runIndex ,Qscales(caseIndex)));

        % Noisy measured data and noiseless nominal measurements
        figure('Name','EKF measurements');
        tiledlayout(5,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:5
            nexttile; hold on;
            plot(t(2: end),yMeasured(i,2: end),'k.','MarkerSize' ,4);
            plot(t,yNom(i,:),'b--','LineWidth' ,1.1);
            ylabel(measNames{i},'Interpreter','latex')
            grid on;
            if i == 4
                legend('Noisy measurement','Nominal measurement','Location','north');
            end
            if i == 5
                xlabel('Time(s)');
            end
            if i~=5
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle(sprintf('Validation run %d: sensor measurements',runIndex));

        % State estimation errors and predicted +/- 2 sigma
        figure('Name','EKF state errors');
        tiledlayout(6,1,'Padding', 'compact', 'TileSpacing', 'tight');

        for i = 1:6
            nexttile; hold on;
            sigma2 = 2* sqrt(squeeze(P(i,i,:)))';
            plot(t,error(i,:),'k','LineWidth' ,1.1);
            plot(t,sigma2 ,'r--','LineWidth' ,1.1);
            plot(t,-sigma2 ,'r--','LineWidth' ,1.1);
            ylabel(['Error ' stateNames{i}],'Interpreter','latex')
            grid on;
            if i == 1
                legend('Error','+2 \sigma','-2 \sigma','Location','east');
            end
            if i == 6
                xlabel('Time(s)');
            end
            if i~=6
                set(gca ,'xticklabel' ,[])
            end
        end
        sgtitle(sprintf('Validation run %d: estimation errors',runIndex));

        % NEES consistency(all runs + comparison of five QKF values)
        figure('Name','EKF NEES');
        tiledlayout(2,1,'Padding', 'compact', 'TileSpacing', 'tight');

        % Individual MC runs for the selected candidate
        nexttile; hold on;
        nees = NEES_val(:,:, caseIndex);
        plot(t(2: end),nees(:,2: end)','Color' ,[0.8 0.8 0.8],'HandleVisibility','off');
        plot(t(2: end),mean(nees(:,2: end) ,1),'b','LineWidth' ,1.6,'DisplayName','Ensemble average');
        yline(NEESbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NEESbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(6,'k-.','LineWidth',1,'DisplayName','Expected NEES = 6');
        set(gca ,'YScale','log');
        title(sprintf('Individual NEES: Q_{KF} = %g Q_{true}',Qscales(caseIndex)));
        xlabel('Time(s)'); ylabel('NEES'); grid on;
        legend('Location','eastoutside');

        % Ensemble averages for all candidates using the SAME validationdata
        nexttile; hold on;
        colors = [lines(length(Qscales)) 0.65* ones(length(Qscales) ,1)];
        for j = 1: length(Qscales)
            plot(t(2: end),mean(NEES_val(:,2:end ,j) ,1), ...
                'Color',colors(j,:),'LineWidth' ,1.3, ...
                'DisplayName',sprintf('Q_{KF} = %g Q_{true}',Qscales(j)));
        end
        yline(NEESbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NEESbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(6,'k-.','LineWidth',1,'DisplayName','Expected NEES = 6');
        set(gca ,'YScale','log');
        title('Validation: average NEES for every candidate');
        xlabel('Time(s)'); ylabel('Average NEES'); grid on;
        legend('Location','eastoutside');

        % NIS consistency(all runs + comparison of five QKF values)
        % Same setup as NEES plots
        figure('Name','EKF NIS');
        tiledlayout(2,1,'Padding', 'compact', 'TileSpacing', 'tight');

        nexttile; hold on;
        nis = NIS_val(:,:, caseIndex);
        plot(t(2: end),nis(:,2: end)','Color' ,[0.8 0.8 0.8],'HandleVisibility','off');
        plot(t(2: end),mean(nis(:,2: end) ,1),'b','LineWidth' ,1.6,'DisplayName','Ensemble average');
        yline(NISbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NISbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(5,'k-.','LineWidth',1,'DisplayName','Expected NIS = 5');
        title(sprintf('Individual NIS: Q_{KF} = %g Q_{true}',Qscales(caseIndex)));
        xlabel('Time(s)'); ylabel('NIS'); grid on;
        legend('Location','eastoutside');

        nexttile; hold on;
        for j = 1: length(Qscales)
            plot(t(2: end),mean(NIS_val(:,2:end ,j) ,1), ...
                'Color',colors(j,:),'LineWidth' ,1.3, ...
                'DisplayName',sprintf('Q_{KF} = %g Q_{true}',Qscales(j)));
        end
        yline(NISbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NISbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(5,'k-.','LineWidth',1,'DisplayName','Expected NIS = 5');
        title('Validation: average NIS for every candidate');
        xlabel('Time(s)'); ylabel('Average NIS'); grid on;
        legend('Location','eastoutside');

        % Tuning vs. validation averages for the selected candidate
        % Useful to check whether a tuning choice affects performance
        figure('Name','EKF tuning vs validation');
        tiledlayout(2,1,'Padding', 'compact', 'TileSpacing', 'tight');

        nexttile; hold on;
        plot(t(2: end),mean(NEES_tune(:,2:end ,caseIndex) ,1),'k-', ...
            'LineWidth' ,1.3,'DisplayName','Tuning');
        plot(t(2: end),mean(NEES_val(:,2:end ,caseIndex) ,1),'b--', ...
            'LineWidth' ,1.3,'DisplayName','Validation');
        yline(NEESbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NEESbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(6,'k-.','LineWidth',1,'HandleVisibility','off');
        set(gca ,'YScale','log');
        title('NEES: tuning vs validation');
        xlabel('Time(s)'); ylabel('Average NEES'); grid on;
        legend('Location','eastoutside');

        nexttile; hold on;
        plot(t(2: end),mean(NIS_tune(:,2:end ,caseIndex) ,1),'k-', ...
            'LineWidth' ,1.3,'DisplayName','Tuning');
        plot(t(2: end),mean(NIS_val(:,2:end ,caseIndex) ,1),'b--', ...
            'LineWidth' ,1.3,'DisplayName','Validation');
        yline(NISbounds(1),'r--','LineWidth',1,'DisplayName','95% lower bound');
        yline(NISbounds(2),'r--','LineWidth',1,'DisplayName','95% upper bound');
        yline(5,'k-.','LineWidth',1,'HandleVisibility','off');
        title('NIS: tuning vs validation');
        xlabel('Time(s)'); ylabel('Average NIS'); grid on;
        legend('Location','eastoutside');
end

%% Part6 plots
if runPart6

        for i = 1:6
            figure();
            tiledlayout(2,1,'Padding', 'compact', 'TileSpacing', 'tight');
            nexttile; hold on; grid on;
            sigma_LKF = 2* sqrt(max(squeeze(P_LKF(i,i,:))',0));
            sigma_EKF = 2* sqrt(max(squeeze(P_EKF(i,i,:))',0));

            fill([t, fliplr(t)], ...
             [xEst_LKF(i,:) + 2* sigma_LKF , fliplr(xEst_LKF(i,:) - 2*sigma_LKF)], ...
             'b', 'FaceAlpha', 0.12, 'EdgeColor', 'none', ...
             'HandleVisibility', 'off');
            fill([t, fliplr(t)], ...
                 [xEst_EKF(i,:) + 2* sigma_EKF , fliplr(xEst_EKF(i,:) - 2*sigma_EKF)], ...
                 'r', 'FaceAlpha', 0.12, 'EdgeColor', 'none', ...
                 'HandleVisibility', 'off');
            plot(t, xEst_LKF(i,:), 'b', 'LineWidth', 1.8);
            plot(t, xEst_EKF(i,:), 'r--', 'LineWidth', 1.8);
            set(gca ,'xticklabel' ,[])
            if i==1
                legend('LKF','EKF','Location','best');
            end
            ylabel(stateNames{i},'Interpreter','latex')

            nexttile; hold on; grid on;
            plot(t,sigma_LKF ,'b','LineWidth' ,1.2);
            plot(t,sigma_EKF ,'r--','LineWidth' ,1.2);
            xlabel('Time(s)');
            ylabel('2\sigma','Interpreter','latex')
            if i==1
                sgtitle('LKF vs. EKF Performance: State Estimate and 2\sigma Uncertainty');
            end
        end
end
