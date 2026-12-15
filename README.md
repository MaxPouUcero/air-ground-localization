# Cooperative air–ground localization

Max Pou Ucero and Victor Turpin Aguayo · ASEN 5044 · University of Colorado Boulder · Fall 2026

We estimated the planar position and heading of a rover and an aircraft from two relative bearings, one range and the aircraft’s position. We compared a linearized Kalman filter along a nominal trajectory with an extended Kalman filter that updates its linearization as it runs.

## Running the comparison

Open this directory in MATLAB (R2021a or later recommended) with Statistics and Machine Learning Toolbox for chi2inv. Run the following in the Command Window.

    SimAll

Keep Qtrue.csv, Rtrue.csv and ydata.csv beside the scripts. SimAll clears the workspace and closes figures. Run in a writable folder since the scripts save intermediate results. The Monte Carlo sweeps can take a while. For the measurement log alone, set plotPart1, runLKF and runEKF to false and leave runPart6 true.

- Data.m loads the covariances and measurements and defines the model parameters.
- Part1.m compares the nonlinear trajectory with the linear perturbation model.
- LKF_main.m and EKF_main.m run the tuning and validation experiments. Compare the ensemble NEES and NIS with the pointwise chi-square bounds from chiBounds.m.
- simulateTruth.m, odeFun.m, measurement.m, H_fun.m and wrapAngle.m implement the simulation and observation helpers.
- Part6.m processes the same measurement log with both filters. The log has no ground truth, so the resulting plots show disagreement between estimates, not absolute errors.

## Source and plotting notes

The 12 MATLAB files were reconstructed from the report appendix. Repairs include joining wrapped PDF lines, restoring MATLAB punctuation, fixing script calls and closing a missing block. The recovered files passed static linting. They have not been rerun in MATLAB.

The original comparison plot in SimAll.m defines sigma_LKF and sigma_EKF as twice the standard deviation, then doubles those arrays again for the shaded regions. The lower curves show 2σ. The shaded half-width is 4σ. This repository preserves the appendix calculation.
