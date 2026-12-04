%% Set the working directory to the source file location.
cd 
%% Set the decimal precision displayed.
format longG % short
format compact

%% Clear the workspace.
clear

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Canard Explosion Representative Curve Estimates for a Dimensionless PN-System
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% --------------------------------------------------------------------------------
% Import Hopf Bifurcation Perturbation and Limit Point of Cycles Datasets
%% -------------------------------------------------------------------------------
% Load the desired jump in periods, or canard explosion (CE), estimates
% results.
load("HB_Curve_Upper_1.mat")

% Load the manually estimated limit point of cycles (LPC) curve.
load('LPC From Integration.mat')

% Load the MatCont estimated LPC curve that was generated from a and take
% only the state variable and parameter values.
dataLPC = load("LPC Curve 2.mat","x");
dataLPC = dataLPC.('x');

% --------------------------------------------------------------------------------
% Subset the Datasets
%% -------------------------------------------------------------------------------
% Use the CE estimates indices to find the corresponding parameter pairs.
estDat = sortrows(mesh(JumpsInd.Data(:,2)-1,:));

% Extract the MatCont LPC parameter pairs and take only the segment with
% 180 < p1 < 315.
mtcDat = sortrows(dataLPC((end-1):end,:)');
mtcDat = mtcDat((180 < mtcDat(:,1)) & (mtcDat(:,1) < 315),:);

% lpcBst = sortrows(bestLPC((end-1):end,:)');
% Sort the shooting method LPC data by p1 and take only the segment with
% 125 <= p1 <= 180.
gerDat = sortrows([p1LPCa' n5LPCa']);
gerDat = gerDat((125 <= gerDat(:,1)) & (gerDat(:,1) <= 180),:);

% Concatenate the LPC data and sort with respect to p1.
lpcDat = sortrows([gerDat; mtcDat]);

% Discard any CE data that whose p1 value exceeds that of the LPC data.
cexDat = estDat((estDat(:,1) <= lpcDat(end,1)),:);

% --------------------------------------------------------------------------------
% Produce Additional (p1,n5) LPC and CE Estimates.
%% -------------------------------------------------------------------------------
% Concatenate and sort the LPC and CE p1 estimates.
indvars = sort([lpcDat(:,1); cexDat(:,1)]);

% Interpolate both the LPC and CE datasets, using ordered pairs
% (p1,n5(p1)), at the previously concatenated p1 values.
interpLPC = interp1(lpcDat(:,1),lpcDat(:,2),indvars,'spline');
interpCEX = interp1(cexDat(:,1),cexDat(:,2),indvars,'spline');

% --------------------------------------------------------------------------------
% Different Upper and Lower CE Curves Estimates
%% -------------------------------------------------------------------------------
% Compute weighted averages on the above interpolated LPC and CE
% approximated n5 values, pulling the CE estimates closer to the LPC curve.
scaledCEX = mean([interpLPC interpCEX],2,Weights=[0.998 0.002]);

% The CE estimates using the MatCont lower Hopf bifurcation curves.
% The first curve segment.
jumps1L = load("HB_Curve_Lower_1.mat","JumpsInd");
jumps1L = jumps1L.('JumpsInd');
szji1 = size(jumps1L(:,2));
mesh1L = load("HB_Curve_Lower_1.mat","mesh");
mesh1L = mesh1L.('mesh');
coords1L = mesh1L(jumps1L(:,2)-1,:);

% The second curve segment.
jumps2L = load("HB_Curve_Lower_2.mat","JumpsInd");
jumps2L = jumps2L.('JumpsInd');
szji2 = size(jumps2L(:,2));
mesh2L = load("HB_Curve_Lower_2.mat","mesh");
mesh2L = mesh2L.('mesh');
coords2L = mesh2L(jumps2L(:,2)-1,:);

% The third curve segment.
jumps3L = load("HB_Curve_Lower_3.mat","JumpsInd");
jumps3L = jumps3L.('JumpsInd');
szji3 = size(jumps3L(:,2));
mesh3L = load("HB_Curve_Lower_3.mat","mesh");
mesh3L = mesh3L.('mesh');
coords3L = mesh3L(jumps3L(:,2)-1,:);

% Additional CE estimates near the lower Hopf bifurcation curve points
% obtained by numerical integration.
pt1L = [125+1e-10 0.4401911];
pt2L = [125.0000001 0.440191];
pt3L = [125.00001 0.4401811];

% Collect the parameter points (p1,n5) and sort them by p1.
ptsLHB = [pt1L; pt2L; pt3L; coords1L; coords2L; coords3L];
ptsLHB = sortrows(ptsLHB);

% The CE estimates using the MatCont upper Hopf bifurcation curves.
% The first curve segment.
jumps1U = load("HB_Curve_Upper_1.mat","JumpsInd");
jumps1U = jumps1U.('JumpsInd');
mesh1U = load("HB_Curve_Upper_1.mat","mesh");
mesh1U = mesh1U.('mesh');
coords1U = mesh1U(jumps1U.Data(:,2)-1,:);
coords1U = coords1U((289.563 <= coords1U(:,1)),:);

% The second curve segment.
jumps2U = load("HB_Curve_Upper_2.mat","JumpsInd");
jumps2U = jumps2U.('JumpsInd');
mesh2U = load("HB_Curve_Upper_2.mat","mesh");
mesh2U = mesh2U.('mesh');
coords2U = mesh2U(jumps2U.Data(:,2),:);

% Collect the parameter points (p1,n5) and sort them by p1.
ptsUHB = sortrows([coords1U; coords2U]);

% Additional CE estimates near the upper Hopf bifurcation curve points
% obtained by numerical integration.
pt1U = [125+1e-10 1.003172];
pt2U = [125.00001 1.003171];
pt3U = [125.001 1.00315];
pt4U = [125.01 1.00304];
pt5U = [125.015 1.00298];
pt6U = [125.018 1.00295];
pt7U = [125.02 1.00292];
PtsUHB = [pt1U; pt2U; pt3U; pt4U; pt5U; pt6U; pt7U];

% --------------------------------------------------------------------------------
% The CE Curves Estimates Are Comprised of PtsUHB, ptsUHB, and ptsLHB
%% -------------------------------------------------------------------------------
% Plot the results.
figure
hold on 
plot([PtsUHB(:,1); indvars],[PtsUHB(:,2); scaledCEX],'--','LineWidth',3,'Color','k')
plot(ptsUHB(:,1),ptsUHB(:,2),'LineStyle','--','LineWidth',3,'Color','k')
plot(ptsLHB(:,1),ptsLHB(:,2),'LineStyle','--','LineWidth',3,'Color','k')
hold off