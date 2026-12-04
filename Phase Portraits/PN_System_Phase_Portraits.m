%% Set the working directory to the source file location.
cd 

%% Set the decimal precision displayed.
format longG % short
format compact

%% Clear the workspace.
clear

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Phase Portraits for a Dimensionless PN-System
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% --------------------------------------------------------------------------------
% Define Model Parameter Ranges
%% -------------------------------------------------------------------------------
% In order by five-tuple:
% -----------------------------------------------
% The original model parameters:
% -----------------------------------------------
% 1) p1,p2,p3,
% 4) n5
pars = [
        100 125 25 ...
        2.5
        ];
% -----------------------------------------------
% The scaled parameters:
% -----------------------------------------------
% 5) r,s,q
pars = [
        pars ...
        1225/444 49/222 8820/37
        ];

% Name the parameters for easier nondimensionalization.
p1=pars(1); p2=pars(2); p3=pars(3); n5=pars(4); r=pars(5);
s=pars(6); q=pars(7);

% Specify the parameter names. Note that these must have the same order as
% the parameter values themselves.
parNames = ["p1","p2","p3","n5", ...
    "b","d","q"];

% Create a matrix of parameter pairs for each region of interest by
% specifying (p1,n5) pairs.
RegPars = [
           50 4; % Region 1
           60 5;
           300 3;
           50 4.6;
           50 4.75; % Region 5
           NaN NaN;
           145 0.80415;
           190 0.5;
           124.99988 0.44031073;
           124.99996 0.44019; % Region 10
           125.1 0.3;
           124.5 0.19;
           150 0.2;
           125.3 0.2207;
           350 0.2 % Region 15
           300 0.32098253; % Region 7 (Canard With Head)
           300 0.32098254; % Region 7 (Canard/Harmonic)
           45 5; % Example (Health Steady State)
           150 0.2; % Example (IMD Steady State)
           50 5; % Example (PMD Steady State)
           ];

% Store the two-parameter bifurcation region numbers in a vector.
regions = 1:15;
regions = [regions 7 7 NaN NaN NaN];

% --------------------------------------------------------------------------------
% Specify Model Initial Conditions
%% -------------------------------------------------------------------------------
% Define a matrix of initial values.
InitVals(1).IVs = [
                   0.240597 0.0650723
                   ];

InitVals(2).IVs = [
                   0.15 0.16;
                   0.3 0.1;
                   0.55 0.03
                   ];

InitVals(3).IVs = [
                   0.5 0.1;
                   1 0.27
                   ];

InitVals(4).IVs = [
                   0.04 0.03;
                   0.125 0.075;
                   0.3 0.06
                   ];

InitVals(5).IVs = [
                   0.03 0.03;
                   0.1 0.06;
                   0.2 0.075;
                   0.3 0.061
                   ];

InitVals(6).IVs = [
                   0.2 0.275;
                   0.4 0.08;
                   0.6 0.33;
                   0.8 0.17
                   ];

InitVals(7).IVs = [
                   0.16 0.3875;
                   0.4 0.1;
                   0.76 0.28
                   ];

InitVals(8).IVs = [
                   0.2 0.4;
                   0.5 0.05;
                   0.8 0.3
                   ];

InitVals(9).IVs = [
                   1.26253e-4 1.72e-3;
                   5.57208e-5 7.6e-4
                   ];

InitVals(10).IVs = [
                    1.46403e-4 2.43682e-3;
                   1.06793e-4 1.61042e-3
                    ];

InitVals(11).IVs = [
                    5.84455e-5 1.15e-3
                    ];

InitVals(12).IVs = [
                    0.1 0.3695
                    ];

InitVals(13).IVs = [
                    0.15 0.35
                    ];

InitVals(14).IVs = [
                    0.65e-4 2.2e-3;
                    1.37906e-4 3.46327e-3
                    ];

InitVals(15).IVs = [
                    0.15 1;
                    0.35 0.65;
                    0.55 0.3;
                    ];

InitVals(16).IVs = [
                    0.08 0.975;
                    0.225 0.75;
                    0.8 0.4
                    ];

InitVals(17).IVs = [
                    0.08 0.97;
                    0.06 0.937;
                    0.8 0.5
                    ];

InitVals(18).IVs = [0.5 0];

InitVals(19).IVs = [0.5 0];

InitVals(20).IVs = [0.5 0];

% --------------------------------------------------------------------------------
% Define the Model System Equations
%% -------------------------------------------------------------------------------
% Define the standard model equations individually.
dxdt = @(x) pars(1)*x(1)*(1-x(1))-pars(2)*x(1)/(1+pars(3)*x(1))-pars(7)*x(1)*x(2);
dydt = @(x) (pars(5)*x(1)+pars(6)*x(2))/(1+pars(5)*x(1)+pars(6)*x(2))-pars(4)*x(2);

% --------------------------------------------------------------------------------
% Set the Phase Plane Plotter Parameters
%% -------------------------------------------------------------------------------
% Choose the region number in order to access the desired model.
RegNum = 2;
% Set the number of points when numerically scanning for equilibria.
NEqScan = 5;
% Define the number of points when numerically scanning for nullclines.
NNullScan = 50;
% Specify the decimal places to round to for classifying equilibria.
eqSigs = 8;
% Store the x-window minima in a vector.
xmin = zeros(1,15);
xmin = [xmin zeros(1,5)];
% Store the x-window maxima in a vector.
xmax = [0.35 0.7 1.2 0.4 0.4 1 1 1 1.5e-4 2.5e-4 0.6e-4 0.2 0.3 1.5e-4 0.8];
xmax = [xmax ones(1,2) 0.7 1 0.8];
% Set the y-window minima in a vector.
ymin = zeros(1,15);
ymin = [ymin zeros(1,5)];
% Set the y-window maxima in a vector.
ymax = [0.1 0.2 0.3 0.1 0.1 0.35 0.45 0.6 2e-3 3e-3 1.5e-3 0.8 0.5 5e-3 1.2];
ymax = [ymax ones(1,2)*1.2 0.1 0.5 0.1];
% Define the horizontal density of the vector field grid.
xdense = 15;
% Define the vertical density of the vector field grid.
ydense = xdense;
% Choose 'Default' or 'Normalize' to transform the vector field data
% depending on the region.
% If the region number is 9, 10, 11, 14 proceed.
if ismember(RegNum,[9:11 14])

    % Do not normalize the vector field arrow data.
    normalize = 'Default';

% Proceed for all other regions.
else

    % Normalize the vector field arrow data.
    normalize = 'Normalize';

end
% Set the vector field arrow normalization scale factor.
normscale = 1;
% Define the separatrix initial value step scaling.
sepInitStep = 1e-6;
% Set the minimum integration time.
tmin = -[ones(1,4)*1e3 ones(1,4)*1e2 ones(1,2)*1e6 ones(1,3)*1e3 5e5 1e4];
tmin = [tmin ones(1,5)*(-1e3)];
% Set the maximum integration time.
tmax = [-tmin(1:4) ones(1,4)*1e3 1e5 -tmin(10:13) 2e5 5e3];
tmax = [tmax ones(1,5)*1e3];
% Specify the numerical zero solver options.
optsZero = optimoptions('fsolve','FunctionTolerance',eps, ...
            'OptimalityTolerance',1e-13, ...
            'StepTolerance',1e-8, ...
            'FiniteDifferenceType','central', ...
            'MaxFunctionEvaluations',1e3, ...
            'MaxIterations',1e3,'Display','final-detailed');
% Set the desired numerical integrator.
odeInt_str = 'ode45';
% Specify the numerical integrator options.
optsODE = odeset('RelTol',1e-14,'AbsTol',1e-14); % ,'NonNegative',1:2);
% Plot the forward-time trajectory ending point if flagged.
trajForwardPoint = 0;
% Plot the backward-time trajectory ending point if flagged.
trajBackwardPoint = 0;
% Plot the backward-time solution with user-specified options.
trajSeparate = 0;
% Plot the initial value point.
trajInitVal = 0;
% Specify the names of the parameters to change.
newNames = [parNames(1) parNames(4)];

% --------------------------------------------------------------------------------
% Convert the Model System Equation Functions Into Strings
%% -------------------------------------------------------------------------------
models = GenerateModels(dxdt,dydt,pars,parNames,RegPars(RegNum,:),newNames);

% --------------------------------------------------------------------------------
% Calculate Orbits and Include Optional Event Function
%% -------------------------------------------------------------------------------
% Specify an ODE event function that depends on the model.
optsODE.Events = @(t,y) StopEvent(t,y,-5e-6,models.zeroFun,1e-20, ...
                    xmin(RegNum),xmax(RegNum),ymin(RegNum),ymax(RegNum));

% Generate solution orbits.
trajectories = GenerateTrajectories(models.odeFun, ...
                InitVals(RegNum).IVs,tmin(RegNum),tmax(RegNum), ...
                odeInt_str,optsODE);

% --------------------------------------------------------------------------------
% Solve the System for Nullclines
%% -------------------------------------------------------------------------------
% nullclines = FindNullclinesSymbolic(models.xNullSym,models.yNullSym,'Y');

% --------------------------------------------------------------------------------
% Solve the System for Equilibria
%% -------------------------------------------------------------------------------
% Scan for equilibrium points using a grid approach.
equilibria = FindEquilibriaSymbolic(models.xNullSym,models.yNullSym, ...
                xmin(RegNum),xmax(RegNum),ymin(RegNum),ymax(RegNum),'X');

% equilibria = ScanForEquilibria(models.zeroFun,NEqScan,xmin(regnum), ...
%             xmax(regnum),ymin(regnum),ymax(regnum),eqSigs,optsZero);

% --------------------------------------------------------------------------------
% Search for Saddle Point Separatrices
%% -------------------------------------------------------------------------------
% Find any existing saddle point stable and unstable mainfolds.
separatrices = FindSaddleSeparatrices(models.odeFun,equilibria, ...
                tmin(RegNum),tmax(RegNum),sepInitStep,odeInt_str,optsODE);

% --------------------------------------------------------------------------------
% Generate the Phase Plane Flow Arrow Data
%% -------------------------------------------------------------------------------
flows = GenerateVectorField(models.zeroFun,xmin(RegNum),xmax(RegNum), ...
            ymin(RegNum),ymax(RegNum),xdense,ydense,normalize,normscale);

% --------------------------------------------------------------------------------
% Set up the Phase Plane Plot
%% -------------------------------------------------------------------------------
% Create a new figure and define its position.
% figure('Position',[6e2 5e2 1200 900])
figure('Position',[1e2 500 800 600])

% Proceed to remove the vertical axis order of magnitude label if the
% region being plotted belongs to a paritcular subgroup.
if ismember(RegNum,9:10)

    % Remove the exponent from the vertical axis.
    ax = gca;
    ax.YAxis.Exponent = 0;

end

% Set the horizontal axis limits.
xlim([xmin(RegNum) xmax(RegNum)])

% Set the vertical axis limits.
ylim([ymin(RegNum) ymax(RegNum)])

% Label the axes.
xlabel('Pathogen (P)','FontSize',28.6)
ylabel('Innate immune response (N)','FontSize',28.6)

% Define a title.
% Proceed if the region number is to be omitted.
if isnan(regions(RegNum))

% Otherwise, include the region.
else

    % The title with a region number.
    title(['Region ' num2str(regions(RegNum),8) ': (p_1,n_5) = (' ...
        num2str(RegPars(RegNum,1),8) ',' ...
        num2str(RegPars(RegNum,2),8) ')'],'FontSize',28.6)

end

% Set the default plot font size.
set(gca,'FontSize',26)

% Store the figure axes position, and the horizontal and vertical window
% limits.
FigPos = get(gca,'Position');
xLim = xlim;
yLim = ylim;

% Enable overlaying plots.
hold on

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%% Set the vector field arrow color, autoscale factor, line width, and
% %%%%% maximum head size.
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
vecfAC = [0.7 0.7 0.7];
vecfAF = [ones(1,8)*0.25 ones(1,3)*0.35 ones(1,2)*0.2 9.5e-2 0.25];
vecfAF = [vecfAF ones(1,2)*0.25 ones(1,3)*0.125];
vecfLW = ones(1,15)*1.5;
vecfLW = [vecfLW ones(1,2)*1.5 ones(1,3)];
vecfMH = [ones(1,8) ones(1,3)*8e-3 ones(1,2) 5e-2 1];
vecfMH = [vecfMH ones(1,5)];
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Plot the vector field.
vcf = quiver(flows.VecFieldX,flows.VecFieldY,flows.VecFieldU, ...
        flows.VecFieldV,'Color',vecfAC,'AutoScale','on', ...
        'AutoScaleFactor',vecfAF(RegNum),'LineWidth',vecfLW(RegNum), ...
        'MaxHeadSize',vecfMH(RegNum),'AlignVertexCenters','on', ...
        'ShowArrowHead','on','Alignment','head');

% --------------------------------------------------------------------------------
% Plot the Nullclines
%% -------------------------------------------------------------------------------
% Proceed if the nullclines structure exists.
if exist('nullclines','var')

    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % %%%%% Set the nullcline line color, line type, and line width.
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    nullLC = [0.5 0.5 0.4];
    nullLT = ':';
    nullLW = 3;
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Create an empty object to hold nullcline plot handles.
    ncs = [];

    % Store the field names.
    NamesNull = fieldnames(nullclines);

    % Check whether the nullclines were found symbolically and depend on Y.
    if strcmp(NamesNull{1},'dxNulloY')

        % Define the symbolic state variable.
        syms Y

        % Plot the nullclines.
        ncs.nX = fplot(nullclines.dxNulloY,Y,nullLT,'LineWidth',nullLW, ...
                'Color',nullLC);
        ncs.nY = fplot(nullclines.dyNulloY,Y,nullLT,'LineWidth',nullLW, ...
                'Color',nullLC);

    % Check whether the nullclines were found symbolically and depend on X.
    elseif strcmp(NamesNull{1},'dxNulloX')

        % Plot the nullclines.
        ncs.nX = fplot(nullclines.dxNulloX,nullLT,'LineWidth',nullLW, ...
                'Color',nullLC);
        ncs.nY = fplot(nullclines.dyNulloX,nullLT,'LineWidth',nullLW, ...
                'Color',nullLC);

    % Check whether the nullclines were found using numerical contours.
    elseif strcmp(NamesNull{1},'dxNullC')

        % Plot the nullclines.
        ncs.nX = plot(nullclines.dxNullC(:,1),nullclines.dxNullC(:,2), ...
                nullLT,'LineWidth',nullLW,'Color',nullLC);
        ncs.nY = plot(nullclines.dyNullC(:,1),nullclines.dyNullC(:,2), ...
                nullLT,'LineWidth',nullLW,'Color',nullLC);

    % Otherwise the nullclines were found using a numerical root finder.
    else

        % Plot the nullclines.
        ncs.nX = scatter(nullclines.dxNull(:,1),nullclines.dxNull(:,2), ...
                20,nullLC,'filled');
        ncs.nY = scatter(nullclines.dyNull(:,1),nullclines.dyNull(:,2), ...
                20,nullLC,'filled');

    end

end

% --------------------------------------------------------------------------------
% Plot the Separatrices
%% -------------------------------------------------------------------------------
% Proceed if the seperatrices structure exists.
if exist('separatrices','var')

    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % %%%%% Set the saddle manifold line color, line type, and line width.
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    seprLC = [0.2 0.2 0.2];
    seprLT = {':' '--' '-'};
    seprLW = [4.25 4.25 1.5];
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Create an empty object to hold separatrix plot handles.
    sps = [];

    % Loop through the saddle points.
    for i = 1:length(separatrices)

        % Plot the first stable manifold solid curve.
        sps(i).SM1s = plot(separatrices(i).SMxy1(:,1), ...
                        separatrices(i).SMxy1(:,2),seprLT{3}, ...
                        'LineWidth',seprLW(1),'Color',seprLC);

        % Plot the second stable manifold solid curve.
        sps(i).SM2s = plot(separatrices(i).SMxy2(:,1), ...
                        separatrices(i).SMxy2(:,2),seprLT{3}, ...
                        'LineWidth',seprLW(1),'Color',seprLC);

        % Plot the first unstable manifold textured curve.
        sps(i).UM1t = plot(separatrices(i).UMxy1(:,1), ...
                        separatrices(i).UMxy1(:,2),seprLT{2}, ...
                        'LineWidth',seprLW(2),'Color',seprLC);

        % Plot the first unstable manifold solid curve.
        sps(i).UM1s = plot(separatrices(i).UMxy1(:,1), ...
                        separatrices(i).UMxy1(:,2),seprLT{3}, ...
                        'LineWidth',seprLW(3),'Color',seprLC);

        % Plot the second unstable manifold textured curve.
        sps(i).UM2t = plot(separatrices(i).UMxy2(:,1),  ...
                        separatrices(i).UMxy2(:,2),seprLT{2}, ...
                        'LineWidth',seprLW(2),'Color',seprLC);

        % Plot the second unstable manifold solid curve.
        sps(i).UM2s = plot(separatrices(i).UMxy2(:,1),  ...
                        separatrices(i).UMxy2(:,2),seprLT{3}, ...
                        'LineWidth',seprLW(3),'Color',seprLC);

    end

end

% --------------------------------------------------------------------------------
% Plot the Trajectories
%% -------------------------------------------------------------------------------
% Proceed if the trajectories structure exists.
if exist('trajectories','var')

    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % %%%%% Set the trajectory line color, line type, and line width.
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    trajLCs = {
              [0.3010 0.7450 0.9330], ...
              [0.9290 0.6940 0.1250], ...
              [0.4940 0.1840 0.5560], ...
              [0.6350 0.0780 0.1840], ...
              [0.4660 0.6740 0.1880], ...
              [0 0.4470 0.7410]
              };
    trajLC = trajLCs{1};
    trajLT = '-';
    trajLTsep = '--';
    trajLW = ones(1,5)*1.75;

    % Set the trajectory initial or final value marker size, color, marker
    % symbol, line width, and edge color.
    trptMZ = 50*1.5;
    trptMC = trajLC;
    trptMS = {'^' 'v' '<' '>' '^' 'v' '<' '>'};
    trptLW = 1*2.5;
    trptEC = trajLC;

    % Set the initial value arrow color, line width, head length, and head
    % width.
    arowAC = trajLC;
    arowLW = 0.5;
    arowHLi = 13/(2*0.75);
    arowHWi = 25/2;
    arowOFi = 2;
    arowHLe = arowHLi*0.75+8;
    arowHWe = arowHWi+15;
    arowOFe = arowOFi+3;
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Create an empty object to hold trajectory and initial value plot
    % handles.
    tjs = [];

    % Loop through the initial conditions.
    for j = 1:size(InitVals(RegNum).IVs,1)

        % Poceed if the seventh region is being plotted.
        if (RegNum == 7) && ismember(j,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{2};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        % Poceed if the eighth region is being plotted.
        elseif (RegNum == 8) && ismember(j,1:3)

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{2};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        % Poceed if the ninth region is being plotted.
        elseif (RegNum == 9) && (j == 2)

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{2};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        % Poceed if the fifteenth region is being plotted.
        elseif RegNum == 15

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{2};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        % Poceed if the seventh region is being plotted.
        elseif (RegNum == 16) && ismember(j,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{2};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        % Poceed if the seventh region is being plotted.
        elseif (RegNum == 17) && ismember(j,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{2};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        end

        % Find the indices of the initial values.
        indIV = find((trajectories(j).XY(:,1) == InitVals(RegNum).IVs(j,1)) ...
            & (trajectories(j).XY(:,2) == InitVals(RegNum).IVs(j,2)));

        % Proceed if forward- and backward-time orbit segments ought to be
        % dinstinguished graphically.
        if trajSeparate == 1

            % Plot the backward-time trajectories.
            tjs(j).tjb = plot(trajectories(j).XY(1:(indIV-1),1), ...
                trajectories(j).XY(1:(indIV-1),2),'LineWidth',trajLW(j), ...
                'LineStyle',trajLTsep,'Color',trajLC);

            % Plot the forward-time trajectories.
            tjs(j).tjf = plot(trajectories(j).XY(indIV:end,1), ...
                trajectories(j).XY(indIV:end,2),'LineWidth',trajLW(j), ...
                'LineStyle',trajLT,'Color',trajLC);

        % Otherwise plot the entire orbit with a single line type.
        else

            % Plot the trajectories.
            tjs(j).tj = plot(trajectories(j).XY(:,1), ...
                trajectories(j).XY(:,2),'LineWidth',trajLW(j),'LineStyle', ...
                trajLT,'Color',trajLC);

        end

        % Proceed if the initial value point ought to be plotted.
        if trajInitVal == 1

            % Plot the initial conditions.
            tjs(j).iv = scatter(InitVals(RegNum).IVs(j,1), ...
                InitVals(RegNum).IVs(j,2),trptMZ,trptMC,trptMS, ...
                'filled','LineWidth',trptLW,'MarkerEdgeColor',trptEC);

        end

        % Try to plot an arrowhead at the initial value in the direction of
        % the flow; this is for solutions with forward-time values.
        try

            % For a forward-time solution, store the initial value
            % components.
            IVx = [trajectories(j).XY(indIV,1) ...
                trajectories(j).XY(indIV+1,1)];
            IVy = [trajectories(j).XY(indIV,2) ...
                trajectories(j).XY(indIV+1,2)];

            % Store the arrowhead location data.
            tjs(j).arowX = IVx;
            tjs(j).arowY = IVy;

            % Plot the exterior arrow at the initial value coordinates.
            tjs(j).arext = annotation('arrow','Color','k','LineWidth', ...
                arowLW,'HeadLength',arowHLe,'LineStyle','none', ...
                'HeadWidth',arowHWe,'X',xAPF(IVx,FigPos,xLim),'Y', ...
                yAPF(IVy,FigPos,yLim));

            % Plot the interior arrow at the initial value coordinates.
            tjs(j).arint = annotation('arrow','Color',arowAC, ...
                'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
                'none','HeadWidth',arowHWi,'X',xAPF(IVx,FigPos,xLim), ...
                'Y',yAPF(IVy,FigPos,yLim));

        % Otherwise, plot an arrowhead at the initial value in the
        % direction of the flow; this is for solutions with only
        % backward-time values.
        catch

            % For a backward-time solution, store the components.
            IVx = [trajectories(j).XY(indIV-arowOFi,1) ...
                trajectories(j).XY(indIV-arowOFi-1,1)];
            IVy = [trajectories(j).XY(indIV-arowOFi,2) ...
                trajectories(j).XY(indIV-arowOFi-1,2)];

            % Plot the exterior arrow at the initial value coordinates.
            tjs(j).arext = annotation('arrow','Color','k','LineWidth', ...
                arowLW,'HeadLength',arowHLe,'LineStyle','none', ...
                'HeadWidth',arowHWe,'X',xAPF(IVx,FigPos,xLim),'Y', ...
                yAPF(IVy,FigPos,yLim));

            % Plot the interior arrow at the initial value coordinates.
            tjs(j).arint = annotation('arrow','Color',arowAC, ...
                'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
                'none','HeadWidth',arowHWi,'X',xAPF(IVx,FigPos,xLim), ...
                'Y',yAPF(IVy,FigPos,yLim));

        end

        % Poceed if the seventh region is being plotted.
        if (RegNum == 7) && ismember(j,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{1};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        % Poceed if the eighth region is being plotted.
        elseif (RegNum == 8) && ismember(j,1:3)

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{1};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        % Poceed if the ninth region is being plotted.
        elseif (RegNum == 9) && (j == 2)

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{1};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        % Poceed if the fifteenth region is being plotted.
        elseif RegNum == 15

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{1};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        % Poceed if the seventh region is being plotted.
        elseif (RegNum == 16) && ismember(j,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{1};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        % Poceed if the seventh region is being plotted.
        elseif (RegNum == 17) && ismember(j,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trajLC = trajLCs{1};
            trptMC = trajLC;
            trptEC = trajLC;
            arowAC = trajLC;

        end

    end

end

% --------------------------------------------------------------------------------
% Plot User-Defined Curves
%% -------------------------------------------------------------------------------
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%% Set the saddle manifold line color, line type, and line width.
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
limcLC = [0.8500 0.3250 0.0980];
limcLT = {':' '--' '-'};
limcLW = [3 3 1];
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Plot extra curves if the separatrices or trajectories structures exist.
% Proceed if the fifth region is being plotted.
if exist('separatrices','var') && (RegNum == 5)

    % Subset the separatrix data to construct an approximate repelling
    % harmonic oscillation.
    R5lenSM = length(separatrices.SMxy1);
    R5dat = separatrices.SMxy1(1:round(R5lenSM*0.013),:);

    % Plot the repelling orbit textured curve using desired options.
    lcs.ROt = plot(R5dat(:,1),R5dat(:,2),limcLT{2},'LineWidth', ...
        limcLW(2),'Color',limcLC);
    % Plot the repelling orbit solid curve using desired options.
    lcs.ROs = plot(R5dat(:,1),R5dat(:,2),limcLT{3},'LineWidth', ...
        limcLW(3),'Color',limcLC);

    % Calculate the coordinates of the arrowhead.
    IndR5 = 7e2;
    R5x = [R5dat(IndR5,1) R5dat(IndR5+1,1)];
    R5y = [R5dat(IndR5,2) R5dat(IndR5+1,2)];

    % Plot the exterior and interior arrowheads.
    lcs.arR5ext = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R5x,FigPos,xLim),'Y',yAPF(R5y,FigPos,yLim));
    lcs.arR5int = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R5x,FigPos,xLim),'Y',yAPF(R5y,FigPos,yLim));

end

% Proceed if the seventh region is being plotted.
if exist('separatrices','var') && exist('trajectories','var') && (RegNum == 7)

    % Subset the separatrix data to construct an approximate attracting
    % relaxation oscillation.
    R7lenUM = length(separatrices.UMxy1);
    R7dat1 = separatrices.UMxy1(round(R7lenUM*0.99):end,:);

    % Plot the attracting orbit data using desired options.
    lcs.AO = plot(R7dat1(:,1),R7dat1(:,2),limcLT{3},'LineWidth', ...
        limcLW(1),'Color',limcLC);

    % Subset the trajectory data to construct an approximate repelling
    % harmonic oscillation.
    R7lenTJ = length(trajectories(1).XY);
    R7dat2 = trajectories(1).XY(1:round(R7lenTJ*0.016),:);

    % Plot the repelling orbit textured curve using desired options.
    lcs.ROt = plot(R7dat2(:,1),R7dat2(:,2),limcLT{2},'LineWidth', ...
        limcLW(2),'Color',limcLC);
    % Plot the repelling orbit solid curve using desired options.
    lcs.ROs = plot(R7dat2(:,1),R7dat2(:,2),limcLT{3},'LineWidth', ...
        limcLW(3),'Color',limcLC);

    % Find an appropriate point along the attracting limit cycle at which
    % to place an arrowhead.
    IndR7aP = find((R7dat1(:,1) < 0.826997) & (R7dat1(:,1) > 0.826995));
    IndR7aN = find((R7dat1(:,2) < 0.0865148) & (R7dat1(:,2) > 0.0865146));
    IndR7aAH = intersect(IndR7aP,IndR7aN);

    % Calculate the coordinates of the arrowhead.
    IndR7 = IndR7aAH(1);
    R7ax = [R7dat1(IndR7,1) R7dat1(IndR7+1,1)];
    R7ay = [R7dat1(IndR7,2) R7dat1(IndR7+1,2)];

    % Plot the exterior and interior arrowheads.
    lcs.arR7aext = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R7ax,FigPos,xLim),'Y',yAPF(R7ay,FigPos,yLim));
    lcs.arR7aint = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R7ax,FigPos,xLim),'Y',yAPF(R7ay,FigPos,yLim));

    % Find an appropriate point along the repelling limit cycle at which
    % to place an arrowhead.
    IndR7bP = find((R7dat2(:,1) < 0.226859) & (R7dat2(:,1) > 0.226857));
    IndR7bN = find((R7dat2(:,2) < 0.36595) & (R7dat2(:,2) > 0.36593));
    IndR7bAH = intersect(IndR7bP,IndR7bN);

    % Calculate the coordinates of the arrowhead.
    IndR7b = IndR7bAH(1);
    R7bx = [R7dat2(IndR7b,1) R7dat2(IndR7b+1,1)];
    R7by = [R7dat2(IndR7b,2) R7dat2(IndR7b+1,2)];

    % Plot the exterior and interior arrowheads.
    lcs.arR7bext = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R7bx,FigPos,xLim),'Y',yAPF(R7by,FigPos,yLim));
    lcs.arR7bint = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R7bx,FigPos,xLim),'Y',yAPF(R7by,FigPos,yLim));

end

% Proceed if the eighth region is being plotted.
if exist('separatrices','var') && (RegNum == 8)

    % Subset the separatrix data to construct an approximate attracting
    % relaxation oscillation.
    R8lenUM = length(separatrices.UMxy1);
    R8dat = separatrices.UMxy1(round(R8lenUM*0.98):end,:);

    % Plot the attracting orbit data using desired options.
    lcs.AO = plot(R8dat(:,1),R8dat(:,2),limcLT{3},'LineWidth', ...
        limcLW(1),'Color',limcLC);

    % Calculate the coordinates of the arrowhead.
    IndR8 = 6e3;
    R8x = [R8dat(IndR8,1) R8dat(IndR8+1,1)];
    R8y = [R8dat(IndR8,2) R8dat(IndR8+1,2)];

    % Plot the exterior and interior arrowheads.
    lcs.arR8ext = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R8x,FigPos,xLim),'Y',yAPF(R8y,FigPos,yLim));
    lcs.arR8int = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R8x,FigPos,xLim),'Y',yAPF(R8y,FigPos,yLim));

    % Plot an additional saddle stable manifold along the vertical axis to
    % fill in graphical gaps.
    xline([0 0],'color','k','LineWidth',4.25,Layer='bottom')

end

% Proceed if the ninth region is being plotted.
if exist('separatrices','var') && (RegNum == 9)

    % Subset the separatrix data to construct an approximate attracting
    % harmonic oscillation.
    R9lenUM = length(separatrices.UMxy1);
    R9dat = separatrices.UMxy1(round(R9lenUM*0.98):end,:);

    % Plot the attracting orbit data using desired options.
    lcs.AO = plot(R9dat(:,1),R9dat(:,2),limcLT{3},'LineWidth', ...
        limcLW(1),'Color',limcLC);

    % Find an appropriate point along the attracting limit cycle at which
    % to place an arrowhead.
    IndR9aP = find((R9dat(:,1) < 7.45932e-5) & (R9dat(:,1) > 7.4593e-5));
    IndR9aN = find((R9dat(:,2) < 9.37759e-4) & (R9dat(:,2) > 9.37757e-4));
    IndR9aAH = intersect(IndR9aP,IndR9aN);

    % Calculate the coordinates of the arrowhead.
    IndR9 = IndR9aAH(1);
    R9x = [R9dat(IndR9,1) R9dat(IndR9+1,1)];
    R9y = [R9dat(IndR9,2) R9dat(IndR9+1,2)];

    % Plot the exterior and interior arrowheads.
    lcs.arR9ext = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R9x,FigPos,xLim),'Y',yAPF(R9y,FigPos,yLim));
    lcs.arR9int = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R9x,FigPos,xLim),'Y',yAPF(R9y,FigPos,yLim));

end

% Proceed if the fifteenth region is being plotted.
if exist('separatrices','var') && (RegNum == 15)

    % Subset the separatrix data to construct an approximate attracting
    % harmonic oscillation.
    R15lenUM = length(separatrices.UMxy1);
    R15dat = separatrices.UMxy1(round(R15lenUM*0.95):end,:);

    % Plot the attracting orbit data using desired options.
    lcs.AO = plot(R15dat(:,1),R15dat(:,2),limcLT{3},'LineWidth', ...
        limcLW(1),'Color',limcLC);

    % Calculate the coordinates of the arrowhead.
    IndR15 = 6.5e3;
    R15x = [R15dat(IndR15,1) R15dat(IndR15+1,1)];
    R15y = [R15dat(IndR15,2) R15dat(IndR15+1,2)];

    % Plot the exterior and interior arrowheads.
    lcs.arR15ext = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R15x,FigPos,xLim),'Y',yAPF(R15y,FigPos,yLim));
    lcs.arR15int = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R15x,FigPos,xLim),'Y',yAPF(R15y,FigPos,yLim));

    % Plot an additional saddle stable manifold along the vertical axis to
    % fill in graphical gaps.
    xline([0 0],'color','k','LineWidth',4.25,Layer='bottom')

end

% Proceed if the sixteenth region is being plotted.
if exist('separatrices','var') && exist('trajectories','var') && (RegNum == 16)

    % Subset the separatrix data to construct an approximate attracting
    % relaxation oscillation.
    R16lenUM = length(separatrices.UMxy1);
    R16dat1 = separatrices.UMxy1(round(R16lenUM*0.98):end,:);

    % Plot the attracting orbit data using desired options.
    lcs.AO = plot(R16dat1(:,1),R16dat1(:,2),limcLT{3},'LineWidth', ...
        limcLW(1),'Color',limcLC);

    % Subset the trajectory data to construct an approximate repelling
    % harmonic oscillation.
    R16lenTJ = length(trajectories(1).XY);
    R16dat2 = trajectories(1).XY(1:round(R16lenTJ*0.0015),:);

    % Plot the repelling orbit textured curve using desired options.
    lcs.ROt = plot(R16dat2(:,1),R16dat2(:,2),limcLT{2},'LineWidth', ...
        limcLW(2),'Color',limcLC);
    % Plot the repelling orbit solid curve using desired options.
    lcs.ROs = plot(R16dat2(:,1),R16dat2(:,2),limcLT{3},'LineWidth', ...
        limcLW(3),'Color',limcLC);

    % Find an appropriate point along the attracting limit cycle at which
    % to place an arrowhead.
    IndR16aP = find((R16dat1(:,1) < 0.135815) & (R16dat1(:,1) > 0.135813));
    IndR16aN = find((R16dat1(:,2) < 0.576017) & (R16dat1(:,2) > 0.576015));
    IndR16aAH = intersect(IndR16aP,IndR16aN);

    % Calculate the coordinates of the arrowhead.
    IndR16a = IndR16aAH(1);
    R16ax = [R16dat1(IndR16a,1) R16dat1(IndR16a+1,1)];
    R16ay = [R16dat1(IndR16a,2) R16dat1(IndR16a+1,2)];

    % Plot the exterior and interior arrowheads.
    lcs.arR16aext = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R16ax,FigPos,xLim),'Y',yAPF(R16ay,FigPos,yLim));
    lcs.arR16aint = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R16ax,FigPos,xLim),'Y',yAPF(R16ay,FigPos,yLim));

    % Find an appropriate point along the repelling limit cycle at which
    % to place an arrowhead.
    IndR16bP = find((R16dat2(:,1) < 0.1335) & (R16dat2(:,1) > 0.13348));
    IndR16bN = find((R16dat2(:,2) < 0.966785) & (R16dat2(:,2) > 0.966783));
    IndR16bAH = intersect(IndR16bP,IndR16bN);

    % Calculate the coordinates of the arrowhead.
    IndR16b = IndR16bAH(1);
    R16bx = [R16dat2(IndR16b,1) R16dat2(IndR16b+1,1)];
    R16by = [R16dat2(IndR16b,2) R16dat2(IndR16b+1,2)];

    % Plot the exterior and interior arrowheads.
    lcs.arR16bext = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R16bx,FigPos,xLim),'Y',yAPF(R16by,FigPos,yLim));
    lcs.arR16bint = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R16bx,FigPos,xLim),'Y',yAPF(R16by,FigPos,yLim));

    % Plot an additional saddle stable manifold along the vertical axis to
    % fill in graphical gaps.
    xline([0 0],'color','k','LineWidth',4.25,Layer='bottom')

end

% Proceed if the seventeenth region is being plotted.
if exist('separatrices','var') && exist('trajectories','var') && (RegNum == 17)

    % Subset the separatrix data to construct an approximate attracting
    % relaxation oscillation.
    R17lenUM = length(separatrices.UMxy1);
    R17dat1 = separatrices.UMxy1(round(R17lenUM*0.98):end,:);

    % Plot the attracting orbit data using desired options.
    lcs.AO = plot(R17dat1(:,1),R17dat1(:,2),limcLT{3},'LineWidth', ...
        limcLW(1),'Color',limcLC);

    % Subset the trajectory data to construct an approximate repelling
    % harmonic oscillation.
    R17lenTJ = length(trajectories(1).XY);
    R17dat2 = trajectories(1).XY(1:round(R17lenTJ*0.0015),:);

    % Plot the repelling orbit textured curve using desired options.
    lcs.ROt = plot(R17dat2(:,1),R17dat2(:,2),limcLT{2},'LineWidth', ...
        limcLW(2),'Color',limcLC);
    % Plot the repelling orbit solid curve using desired options.
    lcs.ROs = plot(R17dat2(:,1),R17dat2(:,2),limcLT{3},'LineWidth', ...
        limcLW(3),'Color',limcLC);

    % Find an appropriate point along the attracting limit cycle at which
    % to place an arrowhead.
    IndR17aP = find((R17dat1(:,1) < 0.169352) & (R17dat1(:,1) > 0.16935));
    IndR17aN = find((R17dat1(:,2) < 0.939543) & (R17dat1(:,2) > 0.939541));
    IndR17aAH = intersect(IndR17aP,IndR17aN);

    % Calculate the coordinates of the arrowhead.
    IndR17a = IndR17aAH(1);
    R17ax = [R17dat1(IndR17a,1) R17dat1(IndR17a+1,1)];
    R17ay = [R17dat1(IndR17a,2) R17dat1(IndR17a+1,2)];

    % Plot the exterior and interior arrowheads.
    lcs.arR17aext = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R17ax,FigPos,xLim),'Y',yAPF(R17ay,FigPos,yLim));
    lcs.arR17aint = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R17ax,FigPos,xLim),'Y',yAPF(R17ay,FigPos,yLim));

    % Find an appropriate point along the repelling limit cycle at which
    % to place an arrowhead.
    IndR17bP = find((R17dat2(:,1) < 0.13068) & (R17dat2(:,1) > 0.13066));
    IndR17bN = find((R17dat2(:,2) < 0.96524) & (R17dat2(:,2) > 0.96522));
    IndR17bAH = intersect(IndR17bP,IndR17bN);

    % Calculate the coordinates of the arrowhead.
    IndR17b = IndR17bAH(1);
    R17bx = [R17dat2(IndR17b,1) R17dat2(IndR17b+1,1)];
    R17by = [R17dat2(IndR17b,2) R17dat2(IndR17b+1,2)];

    % Plot the exterior and interior arrowheads.
    lcs.arR17bext = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R17bx,FigPos,xLim),'Y',yAPF(R17by,FigPos,yLim));
    lcs.arR17bint = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R17bx,FigPos,xLim),'Y',yAPF(R17by,FigPos,yLim));

    % Plot an additional saddle stable manifold along the vertical axis to
    % fill in graphical gaps.
    xline([0 0],'color','k','LineWidth',4.25,Layer='bottom')

end

% --------------------------------------------------------------------------------
% Plot Equilibrium Points and Saddle Manifold Arrows
%% -------------------------------------------------------------------------------
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%% Set the fixed point marker sizes, marker colors, marker symbols,
% %%%%% line width, and edge color.
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
eqsMZs = 110;
eqsMZu = 110;
eqsMZd = 140;
eqsMCs = 'k';
eqsMCu = 'w';
eqsMCd = 'w';
eqsMSs = 'o';
eqsMSu = 'o';
eqsMSd = 'square';
eqsLWs = 2;
eqsLWu = 2;
eqsLWd = 3;
eqsECs = 'k';
eqsECu = 'k';
eqsECd = 'k';
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%% Set the separatrix arrow positions manually by choosing relative
% %%%%% lengths along each stable and unstable manifold from [0,1]
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
SeparArosSM1 = [0 0.88 0.77 0.9 0.9996 0 0.06 0.9 0.92 0.75 0.51 0 0 0.075 0.925];
SeparArosSM1 = [SeparArosSM1 0.1 0.6 zeros(1,2) 0.4];
SeparArosSM2 = [0 0.4 0 0.8 0.88 0 0 0 0.5 0.45 0 0 0 0.65 0.77];
SeparArosSM2 = [SeparArosSM2 zeros(1,4) 0.5];
SeparArosUM1 = [0 0.25 0.75 0.337 0.365 0 0.003 0.0027 0.02 0.6 0.3 0.36 0 0.18 0.0014];
SeparArosUM1 = [SeparArosUM1 0.0024 0.0078 zeros(1,2) 0.375];
SeparArosUM2 = [0 0.6 0 0.5 0.42 0 0 0.6 0.6 0.7 zeros(1,5)];
SeparArosUM2 = [SeparArosUM2 zeros(1,4) 0.6];
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Create an empty object to hold equilibrium point scatter plot handles.
eqs = [];

% Loop through the fixed points.
for k = 1:numel(equilibria)

    % Check whether the fixed point is a saddle.
    if strcmp(equilibria(k).type,'saddle')

        % Set the relative length along a stable or unstable manifold curve
        % at which to place an arrowhead.
        aroSM1 = SeparArosSM1(RegNum);
        aroSM2 = SeparArosSM2(RegNum);
        aroUM1 = SeparArosUM1(RegNum);
        aroUM2 = SeparArosUM2(RegNum);

        % Proceed if the trajectories structure does not exists.
        if ~exist('trajectories','var')

            % Set the initial value arrow color, line width, head length,
            % and head width.
            arowLW = 0.5;
            arowHLi = 13/(2*0.75);
            arowHWi = 25/2;
            arowOFi = 2;
            arowHLe = arowHLi*0.75+8;
            arowHWe = arowHWi+15;
            arowOFe = arowOFi+3;

        end

        % % The first stable manifold.
        % Proceed if the manifold lies in the first quadrant.
        if (sum(separatrices.SMxy1(:,1) < -1e-7) + sum(separatrices.SMxy1(:,2) < -1e-7)) < 10

            % Calculate the coordinates of the arrowhead.
            dxSM1 = gradient(separatrices.SMxy1(:,1));
            dySM1 = gradient(separatrices.SMxy1(:,2));
            LensSM1 = cumtrapz(hypot(dxSM1,dySM1));
            LenSM1 = LensSM1(end);
            [~,IndSM1] = min(abs(LensSM1 - LenSM1*aroSM1));
            SM1x = [separatrices.SMxy1(IndSM1,1) ...
                separatrices.SMxy1(IndSM1+1,1)];
            SM1y = [separatrices.SMxy1(IndSM1,2) ...
                separatrices.SMxy1(IndSM1+1,2)];

            % Plot the arrowhead.
            eqs(k).arSM1ext = annotation('arrow','Color','k', ...
                'LineWidth',arowLW,'HeadLength',arowHLe, ...
                'LineStyle','none','HeadWidth',arowHWe,'X', ...
                xAPF(SM1x,FigPos,xLim),'Y',yAPF(SM1y,FigPos,yLim));
            eqs(k).arSM1int = annotation('arrow','Color',eqsMCd, ...
                'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
                'none','HeadWidth',arowHWi,'X',xAPF(SM1x,FigPos,xLim), ...
                'Y',yAPF(SM1y,FigPos,yLim));

        end

        % % The second stable manifold.
        % Proceed if the manifold lies in the first quadrant.
        if (sum(separatrices.SMxy2(:,1) < -1e-7) + sum(separatrices.SMxy2(:,2) < -1e-7)) < 10

            % Calculate the coordinates of the arrowhead.
            dxSM2 = gradient(separatrices.SMxy2(:,1));
            dySM2 = gradient(separatrices.SMxy2(:,2));
            LensSM2 = cumtrapz(hypot(dxSM2,dySM2));
            LenSM2 = LensSM2(end);
            [~,IndSM2] = min(abs(LensSM2 - LenSM2*aroSM2));
            SM2x = [separatrices.SMxy2(IndSM2,1) ...
                separatrices.SMxy2(IndSM2+1,1)];
            SM2y = [separatrices.SMxy2(IndSM2,2) ...
                separatrices.SMxy2(IndSM2+1,2)];

            % Plot the exterior and interior arrowheads.
            eqs(k).arSM2ext = annotation('arrow','Color','k', ...
                'LineWidth',arowLW,'HeadLength',arowHLe, ...
                'LineStyle','none','HeadWidth',arowHWe,'X', ...
                xAPF(SM2x,FigPos,xLim),'Y',yAPF(SM2y,FigPos,yLim));
            eqs(k).arSM2int = annotation('arrow','Color',eqsMCd, ...
                'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
                'none','HeadWidth',arowHWi,'X',xAPF(SM2x,FigPos,xLim), ...
                'Y',yAPF(SM2y,FigPos,yLim));

        end

        % % The first unstable manifold.
        % Proceed if the manifold lies in the first quadrant.
        if (sum(separatrices.UMxy1(:,1) < -1e-7) + sum(separatrices.UMxy1(:,2) < -1e-7)) < 10

            % Calculate the coordinates of the arrowhead.
            dxUM1 = gradient(separatrices.UMxy1(:,1));
            dyUM1 = gradient(separatrices.UMxy1(:,2));
            LensUM1 = cumtrapz(hypot(dxUM1,dyUM1));
            LenUM1 = LensUM1(end);
            [~,IndUM1] = min(abs(LensUM1 - LenUM1*aroUM1));
            UM1x = [separatrices.UMxy1(IndUM1,1) ...
                separatrices.UMxy1(IndUM1+1,1)];
            UM1y = [separatrices.UMxy1(IndUM1,2) ...
                separatrices.UMxy1(IndUM1+1,2)];

            % Plot the exterior and interior arrowheads.
            eqs(k).arUM1ext = annotation('arrow','Color','k', ...
                'LineWidth',arowLW,'HeadLength',arowHLe, ...
                'LineStyle','none','HeadWidth',arowHWe,'X', ...
                xAPF(UM1x,FigPos,xLim),'Y',yAPF(UM1y,FigPos,yLim));
            eqs(k).arUM1int = annotation('arrow','Color',eqsMCd, ...
                'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
                'none','HeadWidth',arowHWi,'X',xAPF(UM1x,FigPos,xLim), ...
                'Y',yAPF(UM1y,FigPos,yLim));

        end
        
        % % The second unstable manifold.
        % Proceed if the manifold lies in the first quadrant.
        if (sum(separatrices.UMxy2(:,1) < -1e-7) + sum(separatrices.UMxy2(:,2) < -1e-7)) < 10

            % Calculate the coordinates of the arrowhead.
            dxUM2 = gradient(separatrices.UMxy2(:,1));
            dyUM2 = gradient(separatrices.UMxy2(:,2));
            LensUM2 = cumtrapz(hypot(dxUM2,dyUM2));
            LenUM2 = LensUM2(end);
            [~,IndUM2] = min(abs(LensUM2-LenUM2*aroUM2));
            UM2x = [separatrices.UMxy2(IndUM2,1) ...
                separatrices.UMxy2(IndUM2+1,1)];
            UM2y = [separatrices.UMxy2(IndUM2,2) ...
                separatrices.UMxy2(IndUM2+1,2)];

            % Plot the exterior and interior arrowheads.
            eqs(k).arUM2ext = annotation('arrow','Color','k', ...
                'LineWidth',arowLW,'HeadLength',arowHLe, ...
                'LineStyle','none','HeadWidth',arowHWe,'X', ...
                xAPF(UM2x,FigPos,xLim),'Y',yAPF(UM2y,FigPos,yLim));
            eqs(k).arUM2int = annotation('arrow','Color','w', ...
                'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
                'none','HeadWidth',arowHWi,'X',xAPF(UM2x,FigPos,xLim), ...
                'Y',yAPF(UM2y,FigPos,yLim));

        end

        % Plot the equilibrium as a white square.
        eqs(k).eq = scatter(equilibria(k).XY(1),equilibria(k).XY(2), ...
            eqsMZd,eqsMCd,eqsMSd,'filled','LineWidth',eqsLWd, ...
            'MarkerEdgeColor',eqsECd);

    % Otherwise check whether the fixed point is stable or a-stable.
    elseif ismember(equilibria(k).stability,["stable" "a-stable"])

        % Plot the equilibrium as a black circle.
        eqs(k).eq = scatter(equilibria(k).XY(1),equilibria(k).XY(2), ...
            eqsMZs,eqsMCs,eqsMSs,'filled','LineWidth',eqsLWs, ...
            'MarkerEdgeColor',eqsECs);

    % Otherwise the fixed point is unstable and not a saddle.
    else

        % Plot the equilibrium as a white circle.
        eqs(k).eq = scatter(equilibria(k).XY(1),equilibria(k).XY(2), ...
            eqsMZu,eqsMCu,eqsMSu,'filled','LineWidth',eqsLWu, ...
            'MarkerEdgeColor',eqsECu);

    end

end

% --------------------------------------------------------------------------------
% Plot Any Trajectory Markers
%% -------------------------------------------------------------------------------
% Proceed if the trajectories structure exists.
if exist('trajectories','var')

    % Loop through the trajectories.
    for l = 1:size(InitVals(RegNum).IVs,1)

        % Poceed if the seventh region is being plotted.
        if (RegNum == 7) && ismember(l,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{2};
            trptEC = trptMC;

        % Poceed if the eighth region is being plotted.
        elseif (RegNum == 8) && ismember(l,1:3)

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{2};
            trptEC = trptMC;

        % Poceed if the ninth region is being plotted.
        elseif (RegNum == 9) && (l == 2)

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{2};
            trptEC = trptMC;

        % Poceed if the fifteenth region is being plotted.
        elseif RegNum == 15

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{2};
            trptEC = trptMC;

        % Poceed if the seventh region is being plotted.
        elseif (RegNum == 16) && ismember(l,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{2};
            trptEC = trptMC;

        % Poceed if the seventh region is being plotted.
        elseif (RegNum == 17) && ismember(l,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{2};
            trptEC = trptMC;

        end

        % Try to plot a point at the end of the orbit; this is for
        % solutions with forward-time values.
        try
    
            % Proceed if both the forward-time solution and backward-time
            % ending points are to be plotted.
            if (trajForwardPoint == 1) && (trajBackwardPoint == 1)

                % Plot the forward-time solution ending point.
                tjs(l).epf = scatter(trajectories(l).XY(end,1), ...
                    trajectories(l).XY(end,2),trptMZ,trptMC,'filled', ...
                    trptMS{l},'LineWidth',trptLW,'MarkerEdgeColor', ...
                    trptEC*0);

                % Plot the backward-time solution ending point.
                tjs(l).epb = scatter(trajectories(l).XY(1,1), ...
                    trajectories(l).XY(1,2),trptMZ*1.5,trptMC,'filled', ...
                    "hexagram",'LineWidth',trptLW*1.5, ...
                    'MarkerEdgeColor',trptEC*0);

            % Proceed if only the forward-time solution ending point is to
            % be plotted.
            elseif trajForwardPoint == 1

                % Plot the forward-time solution ending point.
                tjs(l).epf = scatter(trajectories(l).XY(end,1), ...
                    trajectories(l).XY(end,2),trptMZ,trptMC,'filled', ...
                    trptMS{l},'LineWidth',trptLW,'MarkerEdgeColor', ...
                    trptEC*0);

            % Proceed if the backward-time solution ending point is to be
            % plotted.
            elseif trajBackwardPoint == 1

                % Plot the backward-time solution ending point.
                tjs(l).epb = scatter(trajectories(l).XY(1,1), ...
                    trajectories(l).XY(1,2),trptMZ,trptMC,'filled', ...
                    trptMS{l},'LineWidth',trptLW,'MarkerEdgeColor', ...
                    trptEC*0);

            end

        % Otherwise, plot a point at the end of the orbit; this is for
        % solutions with only backward-time values.
        catch
    
            % Proceed if the backward-time solution ending point is to be
            % plotted.
            if trajBackwardPoint == 1

                % Plot the backward-time solution ending point.
                tjs(l).epb = scatter(trajectories(l).XY(1,1), ...
                    trajectories(l).XY(1,2),trptMZ,trptMC,'filled', ...
                    trptMS{l},'LineWidth',trptLW,'MarkerEdgeColor', ...
                    trptEC*0);

            end

        end
        
        % Poceed if the seventh region is being plotted.
        if (RegNum == 7) && ismember(l,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{1};
            trptEC = trptMC;

        % Poceed if the eighth region is being plotted.
        elseif (RegNum == 8) && ismember(l,1:3)

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{1};
            trptEC = trptMC;

        % Poceed if the ninth region is being plotted.
        elseif (RegNum == 9) && (l == 2)

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{1};
            trptEC = trptMC;

        % Poceed if the fifteenth region is being plotted.
        elseif RegNum == 15

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{1};
            trptEC = trptMC;

        % Poceed if the seventh region is being plotted.
        elseif (RegNum == 16) && ismember(l,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{1};
            trptEC = trptMC;

        % Poceed if the seventh region is being plotted.
        elseif (RegNum == 17) && ismember(l,2:3)

            % Change the trajectory curve, marker, and arrow colors.
            trptMC = trajLCs{1};
            trptEC = trptMC;

        end

    end

end

% --------------------------------------------------------------------------------
% Add Various Text Labels and Plot Customizations
%% -------------------------------------------------------------------------------
% Disable overlaying plots.
hold off

% Proceed if the third region is being plotted.
if RegNum == 3

    % Plot an additional saddle stable manifold along the vertical axis to
    % fill in graphical gaps.
    xline([0 0],'color','k','LineWidth',4.25,Layer='bottom')

% Otherwise, proceed to plot an overlay zoom box if the fifth region is
% being plotted.
elseif RegNum == 5

    % Create new axes and a box around the smaller zoom figure.
    % FigPos = get(gca,'Position');
    axes('position',[0.575 0.122 0.33 0.33])
    box on
    
    % Set the horizontal and vertical axis limits, and remove the ticks and
    % labels.
    xlim([0.142 0.325])
    ylim([0.065 0.093])
    set(gca,'xtick',[],'ytick',[])

    % Store the figure axes position, and the horizontal and vertical
    % window limits.
    FigPos = get(gca,'Position');
    xLim = xlim;
    yLim = ylim;

    % Enable overlaying plots.
    hold on

    % Plot the trajectory curves.
    zoomR5.TJ3 = copyobj(tjs(3).tj,gca);
    zoomR5.TJ3.LineWidth = zoomR5.TJ3.LineWidth/2;

    % Plot the repelling cycle textured curve.
    zoomR5.ROt = copyobj(lcs.ROt,gca);
    % Plot the repelling cycle solid curve.
    zoomR5.ROs = copyobj(lcs.ROs,gca);

    % Plot the trajectory exterior and interior arrowheads.
    zoomR5.arextTJ3 = annotation('arrow','Color','k','LineWidth', ...
        arowLW,'HeadLength',arowHLe,'LineStyle','none', ...
        'HeadWidth',arowHWe,'X',xAPF(tjs(3).arowX,FigPos,xLim),'Y', ...
        yAPF(tjs(3).arowY,FigPos,yLim));
    zoomR5.arintTJ3 = annotation('arrow','Color',trajLCs{1}, ...
        'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
        'none','HeadWidth',arowHWi,'X', ...
        xAPF(tjs(3).arowX,FigPos,xLim),'Y', ...
        yAPF(tjs(3).arowY,FigPos,yLim));

    % Plot the repelling cycle exterior and interior arrowheads.
    zoomR5.arextRO = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R5x,FigPos,xLim),'Y',yAPF(R5y,FigPos,yLim));
    zoomR5.arintRO = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R5x,FigPos,xLim),'Y',yAPF(R5y,FigPos,yLim));

    % Plot the sink equilibrium.
    zoomR5.EQ = copyobj(eqs(3).eq,gca);
    zoomR5.EQ.LineWidth = zoomR5.EQ.LineWidth/4;

    % Disable overlaying plots.
    hold off

% Proceed to plot an overlay zoom box if the ninth region is being plotted.
elseif RegNum == 9

    % Create new axes and a box around the smaller zoom figure.
    FigPos = get(gca,'Position');
    axes('position',[FigPos(1)*(1-1e-4) 0.5799 0.33 0.33])
    box on
    
    % Set the horizontal and vertical axis limits, and remove the ticks and
    % labels.
    xlim([min(R9dat(:,1))*0.999 max(R9dat(:,1))*1.005])
    ylim([min(R9dat(:,2))*0.999 max(R9dat(:,2))*1.006])
    set(gca,'xtick',[],'ytick',[])

    % Store the figure axes position, and the horizontal and vertical
    % window limits.
    FigPos = get(gca,'Position');
    xLim = xlim;
    yLim = ylim;

    % Enable overlaying plots.
    hold on

    % Plot the separatrices curves.
    zoomR9.SM1s = copyobj(sps.SM1s,gca);
    zoomR9.SM1s.LineWidth = zoomR9.SM1s.LineWidth/2;
    zoomR9.UM1t = copyobj(sps.UM1t,gca);
    zoomR9.UM1t.LineWidth = zoomR9.UM1t.LineWidth/2;
    zoomR9.UM1s = copyobj(sps.UM1s,gca);
    zoomR9.UM1s.LineWidth = zoomR9.UM1s.LineWidth/2;

    % Plot the trajectory curves.
    zoomR9.TJ1 = copyobj(tjs(1).tj,gca);
    zoomR9.TJ1.LineWidth = zoomR9.TJ1.LineWidth/2;
    zoomR9.TJ2 = copyobj(tjs(2).tj,gca);
    zoomR9.TJ2.LineWidth = zoomR9.TJ2.LineWidth/2;

    % Plot the attracting cycle curve.
    zoomR9.AO = copyobj(lcs.AO,gca);
    zoomR9.AO.LineWidth = zoomR9.AO.LineWidth/2;

    % Plot the attracting cycle exterior and interior arrowheads.
    zoomR9.arextAO = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R9x,FigPos,xLim),'Y',yAPF(R9y,FigPos,yLim));
    zoomR9.arintAO = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R9x,FigPos,xLim),'Y',yAPF(R9y,FigPos,yLim));

    % Plot the source equilibrium as a white circle.
    zoomR9.EQ = copyobj(eqs(3).eq,gca);
    zoomR9.EQ.LineWidth = zoomR9.EQ.LineWidth/4;

    % Disable overlaying plots.
    hold off

% Otherwise, proceed to plot an overlay zoom box if the fourteenth region
% is being plotted.
elseif RegNum == 14

    % Create new axes and a box around the smaller zoom figure.
    FigPos = get(gca,'Position');
    axes('position',[0.575 FigPos(1) 0.33 0.33])
    box on
    
    % Set the horizontal and vertical axis limits, and remove the ticks and
    % labels.
    xlim([0 7]*1e-7)
    ylim([1.1 1.4]*1e-3)
    set(gca,'xtick',[],'ytick',[])

    % Store the figure axes position, and the horizontal and vertical
    % window limits.
    FigPos = get(gca,'Position');
    xLim = xlim;
    yLim = ylim;

    % Enable overlaying plots.
    hold on

    % Plot the separatrices curves.
    zoomR14.SM1s = copyobj(sps.SM1s,gca);
    zoomR14.SM1s.LineWidth = zoomR14.SM1s.LineWidth/2;
    zoomR14.UM1t = copyobj(sps.UM1t,gca);
    zoomR14.UM1t.LineWidth = zoomR14.UM1t.LineWidth/2;
    zoomR14.UM1s = copyobj(sps.UM1s,gca);
    zoomR14.UM1s.LineWidth = zoomR14.UM1s.LineWidth/2;

    % Plot the trajectory curves.
    zoomR14.TJ1 = copyobj(tjs(1).tj,gca);
    zoomR14.TJ1.LineWidth = zoomR14.TJ1.LineWidth/2;
    zoomR14.TJ2 = copyobj(tjs(2).tj,gca);
    zoomR14.TJ2.LineWidth = zoomR14.TJ2.LineWidth/2;

    % Find an appropriate point along an orbit with which to place an
    % arrowhead in the zoom box plot.
    zoomR14P = find((trajectories(1).XY(:,1) < 4.79785e-7) & ...
        (trajectories(1).XY(:,1) > 4.79783e-7));
    zoomR14N = find((trajectories(1).XY(:,2) < 0.00131804) & ...
        (trajectories(1).XY(:,2) > 0.00131802));
    zoomR14AH = intersect(zoomR14P,zoomR14N);

    % Calculate the coordinates of the arrowhead.
    ziR14 = zoomR14AH(1);
    ziR14x = [trajectories(1).XY(ziR14,1) trajectories(1).XY(ziR14+1,1)];
    ziR14y = [trajectories(1).XY(ziR14,2) trajectories(1).XY(ziR14+1,2)];

    % Plot the exterior and interior arrowheads manually.
    zoomR14.ArExt = annotation('arrow','Color','k','LineWidth', ...
        arowLW,'HeadLength',arowHLe,'LineStyle','none','HeadWidth', ...
        arowHWe,'X',xAPF(ziR14x,FigPos,xLim),'Y',yAPF(ziR14y,FigPos,yLim));
    zoomR14.ArInt = annotation('arrow','Color',trajLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(ziR14x,FigPos,xLim),'Y',yAPF(ziR14y,FigPos,yLim));

    % Plot the sink equilibrium.
    zoomR14.EQ = copyobj(eqs(3).eq,gca);
    zoomR14.EQ.LineWidth = zoomR14.EQ.LineWidth/4;

    % Disable overlaying plots.
    hold off
    
% Otherwise, proceed to plot an overlay zoom box if the sixteenth region
% is being plotted.
elseif RegNum == 16

    % Create new axes and a box around the smaller zoom figure.
    % FigPos = get(gca,'Position');
    axes('position',[0.575 0.581 0.33 0.33])
    box on
    
    % Set the horizontal and vertical axis limits, and remove the ticks and
    % labels.
    xlim([0.02 0.18])
    ylim([0.93 0.99])
    set(gca,'xtick',[],'ytick',[])

    % Store the figure axes position, and the horizontal and vertical
    % window limits.
    FigPos = get(gca,'Position');
    xLim = xlim;
    yLim = ylim;

    % Enable overlaying plots.
    hold on

    % Plot the separatrices curves.
    zoomR16.UM1t = copyobj(sps.UM1t,gca);
    zoomR16.UM1t.LineWidth = zoomR16.UM1t.LineWidth/2;
    zoomR16.UM1s = copyobj(sps.UM1s,gca);
    zoomR16.UM1s.LineWidth = zoomR16.UM1s.LineWidth/2;

    % Plot the trajectory curves.
    zoomR16.TJ1 = copyobj(tjs(1).tj,gca);
    zoomR16.TJ1.LineWidth = zoomR16.TJ1.LineWidth/2;
    zoomR16.TJ2 = copyobj(tjs(2).tj,gca);
    zoomR16.TJ2.LineWidth = zoomR16.TJ2.LineWidth/2;
    zoomR16.TJ3 = copyobj(tjs(3).tj,gca);
    zoomR16.TJ3.LineWidth = zoomR16.TJ3.LineWidth/2;

    % Plot the attracting cycle curve.
    zoomR16.AO = copyobj(lcs.AO,gca);

    % Plot the repelling cycle textured curve.
    zoomR16.ROt = copyobj(lcs.ROt,gca);
    % Plot the repelling cycle solid curve.
    zoomR16.ROs = copyobj(lcs.ROs,gca);

    % Plot the trajectory exterior and interior arrowheads.
    zoomR16.arextTJ1 = annotation('arrow','Color','k','LineWidth', ...
        arowLW,'HeadLength',arowHLe,'LineStyle','none', ...
        'HeadWidth',arowHWe,'X',xAPF(tjs(1).arowX,FigPos,xLim),'Y', ...
        yAPF(tjs(1).arowY,FigPos,yLim));
    zoomR16.arintTJ1 = annotation('arrow','Color',trajLCs{1}, ...
        'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
        'none','HeadWidth',arowHWi,'X', ...
        xAPF(tjs(1).arowX,FigPos,xLim),'Y', ...
        yAPF(tjs(1).arowY,FigPos,yLim));

    % Plot the repelling cycle exterior and interior arrowheads.
    zoomR16.arextRO = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R16bx,FigPos,xLim),'Y',yAPF(R16by,FigPos,yLim));
    zoomR16.arintRO = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R16bx,FigPos,xLim),'Y',yAPF(R16by,FigPos,yLim));

    % Plot the sink equilibrium.
    zoomR16.EQ = copyobj(eqs(2).eq,gca);
    zoomR16.EQ.LineWidth = zoomR16.EQ.LineWidth/4;

    % Disable overlaying plots.
    hold off


% Otherwise, proceed to plot an overlay zoom box if the fourteenth region
% is being plotted.
elseif RegNum == 17

    % Create new axes and a box around the smaller zoom figure.
    % FigPos = get(gca,'Position');
    axes('position',[0.575 0.581 0.33 0.33])
    box on
    
    % Set the horizontal and vertical axis limits, and remove the ticks and
    % labels.
    xlim([0.02 0.2])
    ylim([0.92 0.99])
    set(gca,'xtick',[],'ytick',[])

    % Store the figure axes position, and the horizontal and vertical
    % window limits.
    FigPos = get(gca,'Position');
    xLim = xlim;
    yLim = ylim;

    % Enable overlaying plots.
    hold on

    % Plot the separatrices curves.
    zoomR17.SM1s = copyobj(sps.SM1s,gca);
    zoomR17.SM1s.LineWidth = zoomR17.SM1s.LineWidth/2;
    zoomR17.UM1t = copyobj(sps.UM1t,gca);
    zoomR17.UM1t.LineWidth = zoomR17.UM1t.LineWidth/2;
    zoomR17.UM1s = copyobj(sps.UM1s,gca);
    zoomR17.UM1s.LineWidth = zoomR17.UM1s.LineWidth/2;

    % Plot the trajectory curves.
    zoomR17.TJ1 = copyobj(tjs(1).tj,gca);
    zoomR17.TJ1.LineWidth = zoomR17.TJ1.LineWidth/2;
    zoomR17.TJ2 = copyobj(tjs(2).tj,gca);
    zoomR17.TJ2.LineWidth = zoomR17.TJ2.LineWidth/2;
    zoomR17.TJ3 = copyobj(tjs(3).tj,gca);
    zoomR17.TJ3.LineWidth = zoomR17.TJ3.LineWidth/2;

    % Plot the attracting cycle curve.
    zoomR17.AO = copyobj(lcs.AO,gca);

    % Plot the repelling cycle textured curve.
    zoomR17.ROt = copyobj(lcs.ROt,gca);
    % Plot the repelling cycle solid curve.
    zoomR17.ROs = copyobj(lcs.ROs,gca);

    % Plot the trajectory exterior and interior arrowheads.
    zoomR17.arextTJ1 = annotation('arrow','Color','k','LineWidth', ...
        arowLW,'HeadLength',arowHLe,'LineStyle','none', ...
        'HeadWidth',arowHWe,'X',xAPF(tjs(1).arowX,FigPos,xLim),'Y', ...
        yAPF(tjs(1).arowY,FigPos,yLim));
    zoomR17.arintTJ1 = annotation('arrow','Color',trajLCs{1}, ...
        'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
        'none','HeadWidth',arowHWi,'X', ...
        xAPF(tjs(1).arowX,FigPos,xLim),'Y', ...
        yAPF(tjs(1).arowY,FigPos,yLim));
    zoomR17.arextTJ2 = annotation('arrow','Color','k','LineWidth', ...
        arowLW,'HeadLength',arowHLe,'LineStyle','none', ...
        'HeadWidth',arowHWe,'X',xAPF(tjs(2).arowX,FigPos,xLim),'Y', ...
        yAPF(tjs(2).arowY,FigPos,yLim));
    zoomR17.arintTJ2 = annotation('arrow','Color',trajLCs{2}, ...
        'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
        'none','HeadWidth',arowHWi,'X', ...
        xAPF(tjs(2).arowX,FigPos,xLim),'Y', ...
        yAPF(tjs(2).arowY,FigPos,yLim));
    zoomR17.arextTJ3 = annotation('arrow','Color','k','LineWidth', ...
        arowLW,'HeadLength',arowHLe,'LineStyle','none', ...
        'HeadWidth',arowHWe,'X',xAPF(tjs(3).arowX,FigPos,xLim),'Y', ...
        yAPF(tjs(3).arowY,FigPos,yLim));
    zoomR17.arintTJ3 = annotation('arrow','Color',trajLCs{2}, ...
        'LineWidth',arowLW,'HeadLength',arowHLi,'LineStyle', ...
        'none','HeadWidth',arowHWi,'X', ...
        xAPF(tjs(3).arowX,FigPos,xLim),'Y', ...
        yAPF(tjs(3).arowY,FigPos,yLim));

    % Plot the attracting cycle exterior and interior arrowheads.
    zoomR17.arextAO = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R17ax,FigPos,xLim),'Y',yAPF(R17ay,FigPos,yLim));
    zoomR17.arintAO = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R17ax,FigPos,xLim),'Y',yAPF(R17ay,FigPos,yLim));

    % Plot the repelling cycle exterior and interior arrowheads.
    zoomR17.arextRO = annotation('arrow','Color','k', ...
        'LineWidth',arowLW,'HeadLength',arowHLe, ...
        'LineStyle','none','HeadWidth',arowHWe,'X', ...
        xAPF(R17bx,FigPos,xLim),'Y',yAPF(R17by,FigPos,yLim));
    zoomR17.arintRO = annotation('arrow','Color',limcLC,'LineWidth', ...
        arowLW,'HeadLength',arowHLi,'LineStyle','none','HeadWidth', ...
        arowHWi,'X',xAPF(R17bx,FigPos,xLim),'Y',yAPF(R17by,FigPos,yLim));

    % Plot the sink equilibrium.
    zoomR17.EQ = copyobj(eqs(2).eq,gca);
    zoomR17.EQ.LineWidth = zoomR17.EQ.LineWidth/4;

    % Disable overlaying plots.
    hold off

end

% --------------------------------------------------------------------------------
% Define Functions
%% -------------------------------------------------------------------------------
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that formats the model anonymous numerical function handles
% into various formats used in other phase plane functions.
function models = GenerateModels(dxdt,dydt,params,ParNames,NewPars,NewNames)

    % Create an empty object in which to save output.
    models = [];

    % Convert the function system equations into string equations.
    dxdt_str = func2str(dxdt);
    dydt_str = func2str(dydt);

    % Find the string indices at which the commercial ats reside.
    indCx = regexp(dxdt_str,regexptranslate('wildcard','@(*)'));
    indCy = regexp(dydt_str,regexptranslate('wildcard','@(*)'));

    % Store the function argument strings.
    dxFunArg = dxdt_str(indCx:(indCx+3));
    dyFunArg = dydt_str(indCy:(indCy+3));

    % Delete the function arguments for each string equation.
    dx_str = erase(dxdt_str,dxFunArg);
    dy_str = erase(dydt_str,dyFunArg);

    % Replace the string function variables with x's.
    dx_str = strrep(dx_str,dxFunArg(3),'x');
    dy_str = strrep(dy_str,dyFunArg(3),'x');

    % Check whether exactly three inputs were provided, and if the second
    % is numeric and nonempty.
    if (nargin == 3) && isnumeric(params) && ~isempty(params)

        % Store the parameter vector name as a string.
        parName = inputname(3);

        % Loop through the parameters and substitute their values as
        % strings into the string system terms.
        for i = 1:numel(params)

            % Create a string for the ith parameter.
            par_str = strcat(parName,"(" + i + ")");

            % Check whether the parameter is part of the dx/dt equation.
            if contains(dx_str,par_str)

                % Substitute the string paramter value into the string
                % system terms.
                dx_str = strrep(dx_str,par_str,num2str(params(i),16));

            end

            % Check whether the parameter is part of the dy/dt equation.
            if contains(dy_str,par_str)

                % Substitute the string paramter value into the string
                % system terms.
                dy_str = strrep(dy_str,par_str,num2str(params(i),16));

            end

        end

    % Otherwise, check if exactly six inputs were provided.
    elseif nargin == 6

        % Store the parameter vector name as a string.
        parName = inputname(3);

        % Copy the inputted parameters.
        new_pars = params;

        % Change the specified model parameters by looping through the
        % specified string vector of names.
        for i = 1:length(NewPars)

            % Change the parameter value.
            new_pars(ParNames == NewNames(i)) = NewPars(i);

        end

        % Loop through the parameters and substitute their values as
        % strings into the string system terms.
        for j = 1:numel(new_pars)

            % Create a string for the ith parameter.
            par_str = strcat(parName,"(" + j + ")");

            % Check whether the parameter is part of the dx/dt equation.
            if contains(dx_str,par_str)

                % Substitute the string paramter value into the string
                % system terms.
                dx_str = strrep(dx_str,par_str,num2str(new_pars(j),16));

            end

            % Check whether the parameter is part of the dy/dt equation.
            if contains(dy_str,par_str)

                % Substitute the string paramter value into the string
                % system terms.
                dy_str = strrep(dy_str,par_str,num2str(new_pars(j),16));

            end

        end

    end

    % Format a string that embodies the two-dimensional system that will be
    % numerically solved by the ordinary differential equations (ODE)
    % algorithm.
    odeFun_str = "@(t,x)[(" + dx_str + "); (" + dy_str + ");];";

    % Create a vector-valued anonymous function handle from the string ODE
    % system for numerical integration.
    odeFun = str2func(odeFun_str);

    % Try to evalaute dxdt at a point to see if it meets formating
    % requirements.
    try

        % Convert the dxdt anonymous function into a string, and then back
        % into a function.
        dxdtTry = func2str(odeFun);
        dxdtTry = str2func(dxdtTry);

        % Substitute exp(pi) into all state variables.
        dxdtTry(0,[exp(pi) exp(pi)]);

    % If any failures occur, proceed.
    catch

        % Display an error message and terminate the function.
        error('A model equation does not meet the expected formatting requirements or a parameter vector was not provided.')

    end

    % Create a vector-valued anonymous function handle for numerical
    % equilibria.
    zeroFun = @(x) odeFun(0,x);

    % Format strings for each model equation that will be used to generate
    % the system nullclines.
    dx_null_str = replace(dx_str,["x(1)" "x(2)"],["X" "Y"]);
    dx_null_str_sym = dx_null_str;
    dx_null_str_sym = "@(X,Y) " + dx_null_str_sym;
    dx_null_str = replace(dx_null_str,["*","^","/"],[".*",".^","./"]);
    dx_null_str = "@(X,Y) " + dx_null_str;
    dy_null_str = replace(dy_str,["x(1)" "x(2)"],["X" "Y"]);
    dy_null_str_sym = dy_null_str;
    dy_null_str_sym = "@(X,Y) " + dy_null_str_sym;
    dy_null_str = replace(dy_null_str,["*","^","/"],[".*",".^","./"]);
    dy_null_str = "@(X,Y) " + dy_null_str;

    % Create vector-valued anonymous function handles from the string ODE
    % system equations for numerical nullclines.
    xNullFun = str2func(dx_null_str);
    yNullFun = str2func(dy_null_str);

    % Create symbolic function handles from the string ODE system equations
    % for symbolic nullclines or symbolic equilibria.
    syms X Y
    xNullSym(X,Y) = str2sym(dx_null_str_sym);
    yNullSym(X,Y) = str2sym(dy_null_str_sym);

    % Store the models in the output structure.
    models.odeFun = odeFun;
    models.zeroFun = zeroFun;
    models.xNullFun = xNullFun;
    models.yNullFun = yNullFun;
    models.xNullSym = xNullSym;
    models.yNullSym = yNullSym;

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that scans the plane for system fixed points.
function equilibria = ScanForEquilibria(fun,NEqScan,xmin,xmax,ymin,ymax,eqSigs,options)

    % Check whether an eighth input was provided and if it is a structure.
    if (nargin > 7) && ~isa(options,'optim.options.Fsolve')

        % Display an error message and terminate the function.
        error('The optional input must be optimization options for the fsolve numerical root finder.')

    end

    % Check to see if the optimization options object was omitted.
    if nargin < 8

        % Set the default optimization options.
        options = optimoptions('fsolve','FunctionTolerance',1e-10, ...
                    'OptimalityTolerance',1e-8, ...
                    'StepTolerance',1e-6, ...
                    'FiniteDifferenceType','central', ...
                    'MaxFunctionEvaluations',1e3, ...
                    'MaxIterations',1e3);

    end

    % Define the horizontal and vertical search values.
    xbnd = linspace(xmin,xmax,NEqScan);
    ybnd = linspace(ymin,ymax,NEqScan);
    
    % Create a grid of ordered pairs.
    [X,Y] = meshgrid(xbnd,ybnd);
    
    % Convert the grid matrices into vectors.
    x = X(:);
    y = Y(:);

    % Construct an empty object to hold the fixed point data.
    equilibria = [];

    % Loop through the ordered pairs.
    for i = 1:numel(x)

        % Use the ith ordered pair as the guess for the zero solver.
        XY0 = [x(i); y(i)];

        % Store the equilibrium point estimate produced by the root finder.
        equilibria = FindEquilibriaNumeric(fun,equilibria,XY0,xmin,xmax,ymin,ymax,eqSigs,options);

    end

    % Store the number of equilibrium points.
    eqNum = numel(equilibria);

    % If more than two quilibria exist, proceed to attempt the removal of
    % non-unique fixed points.
    if eqNum > 2

        % Create a matrix of NaNs to hold the fixed points and their norms.
        XYeqMat= NaN(eqNum,2);

        % Create a matrix of NaNs to hold the objective function zeros and
        % their norms.
        FeqMat= NaN(eqNum,2);

        % Loop through the equilibria.
        for j = 1:eqNum

            % Store the steady states in the equilibrium matrix.
            XYeqMat(j,:) = equilibria(j).XY';

            % Store the objective function zeros in the equilibrium
            % matrix.
            FeqMat(j,:) = equilibria(j).F';

        end

    end

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that finds the zeros of the system equations numerically.
function equilibria = FindEquilibriaNumeric(fun,equilibria,XY0,xmin,xmax,ymin,ymax,eqSigs,options)

    % Search for an equilibrium point.
    [XY,F,exitFlag,~,J] = fsolve(fun,XY0,options);

    % If the solver exit flag is greater than zero, proceed.
    if(exitFlag >= 1)

        % Round the equilibrium point components to the selected number of
        % digits.
        % XY = round(XY,eqSigs);

        % Set the skip flag to false.
        eqSkipFlag = false;

        % If the equilibrium lies outside the phase plane window, omit it.
        if(XY(1) > xmax || XY(1) < xmin  || XY(2) > ymax || XY(2) < ymin)

            % % Empty the fixed point indices object.
            % idx = [];

            % Set the skip flag to true.
            eqSkipFlag = true;

        end

        % Store the number of discovered equilibrium points.
        eqNum = numel(equilibria);

        % Loop through the equilibria.
        for i = 1:eqNum

            % Round the fixed points to combat subtle numerical
            % differences; proceed if there are any repeated points.
            if(round(XY,eqSigs) == round(equilibria(i).XY,eqSigs))

                % Set the skip flag to true.
                eqSkipFlag = true;

                % % Store the equilibrium's index.
                % idx = i;

            end

        end

        % If the fixed point was new then proceed to record it.
        if(~eqSkipFlag)

            % Calculate the Jacobian eigenvectors and eigenvalues.
            [V,D] = eig(J);

            % Store the eigenvalues as a vector.
            lambda = diag(D)';

            % Classify the fixed point using the eigenvalues.
            [eqType,stability] = ClassifyEquilibria(lambda,eqSigs);

            % Loop through the eigenvalues to check for a degenerate
            % equilibrium.
            for j = 1:2

                % Round the eigenvalue to the chosen significan digits to
                % see if is equivalent to numerical zero.
                if(round(lambda(j),eqSigs) == 0)

                    % Zero out the eigenvector associated with a zero
                    % eigenvalue.
                    V(:,j) = V(:,j)*0;

                end

            end

            % Store data related to the equilibrium point.
            % Increase the fixed point index.
            k = eqNum+1;
            % Save the equilibrium point coordinates.
            equilibria(k).XY = XY';
            % Save the system value at the fixed point.
            equilibria(k).F = F';
            % Save the equilibrium type.
            equilibria(k).type = eqType;
            % Save the stability code.
            equilibria(k).stability = stability;
            % Save the system Jacobian at the fixed point.
            equilibria(k).J = J;
            % Save the eigenvalues.
            equilibria(k).lambda = lambda;
            % Save the matrix of eigenvectors.
            equilibria(k).V = V;
            % Save the matrix of eigenvalues.
            equilibria(k).D = D;

        end

    else

        % If an equilibrium could not be found, then print an error.
        fprintf("An equilibrium near the given point could not be found.");

    end           

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that finds the zeros of the system equations symbolically.
function equilibria = FindEquilibriaSymbolic(dxdt,dydt,xmin,xmax,ymin,ymax,var)

    % Check whether a third input was provided and if it is neither 'X',
    % "X", 'Y', nor "Y".
    if (nargin > 6) && ~strcmp(var,'X') && ~strcmp(var,'Y')

        % Display an error message and terminate the function.
        error('The optional input must be a string ''X'' or ''Y'' specifying the state variable to initially solve for.')

    end

    % Check to see if the variable string was omitted.
    if nargin < 7

        % Set the variable string to 'X'.
        var = 'X';

    end

    % Create an empty structure object.
    equilibria = [];

    % Define symbolic variables.
    syms X Y

    % If X is the variable to solve for, or if no variable was provided,
    % proceed.
    if var == 'X'

        % Solve the system equations for functions X = X(Y) that produce
        % zeros.
        dxNullFun = solve(dxdt == 0,X);
        dyNullFun = solve(dydt == 0,X);

        % Store the number of such function solutions per model equation.
        XoYdxNum = numel(dxNullFun);
        XoYdyNum = numel(dyNullFun);

        % Commence if both of the equations contain solutions.
        if (XoYdxNum > 0) && (XoYdyNum > 0)

            % Set an index counter, dependent on the loop variables, to
            % zero.
            i = 0;

            % Loop through the number of dXdt solutions.
            for j = 1:XoYdxNum

                % Loop through the number of dYdt solutions.
                for k = 1:XoYdyNum

                    % Set the dXdt and dYdt nullcline functions X(Y) equal
                    % to each other and solve for the solution Y
                    % components.
                    SolY = solve(dxNullFun(j) == dyNullFun(k),Y);

                    % Remove any imaginary entries.
                    SolY = SolY(imag(SolY) == 0);

                    % Store the number of fixed points.
                    eqNum = numel(SolY);

                    % If an equilibrium point was detected, proceed.
                    if ~isempty(eqNum)

                        % Substitute the Y-component solutions into the
                        % corresponding dXdt nullcline function X(Y) to
                        % obtain the associated solution X components.
                        SolX = subs(dxNullFun(j),Y,SolY);

                        % Compute the system Jacobian matrix.
                        Jac = jacobian([dxdt dydt],[X Y]);

                        % Loop through the fixed points.
                        for l = 1:eqNum

                            % Check whether the equilibrium point lies
                            % inside of the planar region of interest.
                            if (SolX(l) >= xmin) && ...
                                (SolY(l) >= ymin) && ...
                                (SolX(l) <= xmax) && ...
                                (SolY(l) <= ymax)

                                % Increase the index counter.
                                i = i+1;

                                % Substitute the X and Y solution
                                % components into dXdt and dYdt; this
                                % should produce zeros.
                                FeqX = subs(dxdt,[X Y],[SolX(l) SolY(l)]);
                                FeqY = subs(dydt,[X Y],[SolX(l) SolY(l)]);

                                % Remove the input arguments from the
                                % system value at the fixed points.
                                FeqX = FeqX(0,0);
                                FeqY = FeqY(0,0);

                                % Evaluate the Jacobian at the equilibrium
                                % point.
                                J = Jac(SolX(l),SolY(l));

                                % Retrieve associated the eigenvector and
                                % eigenvalue matrices.
                                [V,D] = eig(J);

                                % Extract the eigenvalue vector.
                                lambda = diag(D)';

                                % Classify the fixed point using the
                                % eigenvalues.
                                [eqType,stability] = ClassifyEquilibria(double(lambda),16);

                                % Loop through the eigenvalues to check for
                                % a degenerate equilibrium.
                                for m = 1:2

                                    % Round the eigenvalue to the chosen
                                    % significan digits to see if is
                                    % equivalent to numerical zero.
                                    if (round(double(lambda(m)),16) == 0)

                                        % Zero out the eigenvector
                                        % associated with a zero
                                        % eigenvalue.
                                        V(:,m) = V(:,m)*0;

                                    end

                                end

                                % Store data related to the equilibrium
                                % point.
                                % Save the equilibrium point coordinates.
                                equilibria(i).XY = double([SolX(l) SolY(l)]);
                                % Save the system value at the fixed point.
                                equilibria(i).F = double([FeqX FeqY]);
                                % Save the equilibrium type.
                                equilibria(i).type = eqType;
                                % Save the stability code.
                                equilibria(i).stability = stability;
                                % Save the system Jacobian at the fixed
                                % point.
                                equilibria(i).J = double(J);
                                % Save the eigenvalues.
                                equilibria(i).lambda = double(lambda);
                                % Save the matrix of eigenvectors.
                                equilibria(i).V = double(V);
                                % Save the matrix of eigenvalues.
                                equilibria(i).D = double(D);

                            end

                        end

                    end

                end

            end

        end

    % Otherwise use Y as the variable to solve for.
    else

        % Solve the system equations for functions Y = Y(X) that produce
        % zeros.
        dxNullFun = solve(dxdt == 0,Y);
        dyNullFun = solve(dydt == 0,Y);

        % Store the number of such function solutions per model equation.
        YoXdxNum = numel(dxNullFun);
        YoXdyNum = numel(dyNullFun);

        % Commence if both of the equations contain solutions.
        if (YoXdxNum > 0) && (YoXdyNum > 0)

            % Set an index counter, dependent on the loop variables, to
            % zero.
            i = 0;

            % Loop through the number of dXdt solutions.
            for j = 1:YoXdxNum

                % Loop through the number of dYdt solutions.
                for k = 1:YoXdyNum

                    % Set the dXdt and dYdt nullcline functions Y(X) equal
                    % to each other and solve for the solution X
                    % components.
                    SolX = solve(dxNullFun(j) == dyNullFun(k),X);
                    
                    % Remove any imaginary entries.
                    SolX = SolX(imag(SolX) == 0);

                    % Store the number of fixed points.
                    eqNum = numel(SolX);

                    % If an equilibrium point was detected, proceed.
                    if ~isempty(eqNum)

                        % Substitute the X-component solutions into the
                        % corresponding dXdt nullcline function Y(X) to
                        % obtain the associated solution Y components.
                        SolY = subs(dxNullFun(j),X,SolX);

                        % Compute the system Jacobian matrix.
                        Jac = jacobian([dxdt dydt],[X Y]);

                        % Loop through the fixed points.
                        for l = 1:eqNum

                            % Check whether the equilibrium point lies
                            % inside of the planar region of interest.
                            if (SolX(l) >= xmin) && ...
                                (SolY(l) >= ymin) && ...
                                (SolX(l) <= xmax) && ...
                                (SolY(l) <= ymax)

                                % Increase the index counter.
                                i = i+1;

                                % Substitute the X and Y solution
                                % components into dXdt and dYdt; this
                                % should produce zeros.
                                FeqX = subs(dxdt,[X Y],[SolX(l) SolY(l)]);
                                FeqY = subs(dydt,[X Y],[SolX(l) SolY(l)]);

                                % Remove the input arguments from the
                                % system value at the fixed points.
                                FeqX = FeqX(0,0);
                                FeqY = FeqY(0,0);

                                % Evaluate the Jacobian at the equilibrium
                                % point.
                                J = Jac(SolX(l),SolY(l));

                                % Retrieve associated the eigenvector and
                                % eigenvalue matrices.
                                [V,D] = eig(J);

                                % Extract the eigenvalue vector.
                                lambda = diag(D)';

                                % Classify the fixed point using the
                                % eigenvalues.
                                [eqType,stability] = ClassifyEquilibria(double(lambda),16);

                                % Loop through the eigenvalues to check for
                                % a degenerate equilibrium.
                                for m = 1:2

                                    % Round the eigenvalue to the chosen
                                    % significan digits to see if is
                                    % equivalent to numerical zero.
                                    if (round(double(lambda(m)),16) == 0)

                                        % Zero out the eigenvector
                                        % associated with a zero
                                        % eigenvalue.
                                        V(:,m) = V(:,m)*0;

                                    end

                                end

                                % Store data related to the equilibrium
                                % point.
                                % Save the equilibrium point coordinates.
                                equilibria(i).XY = double([SolX(l) SolY(l)]);
                                % Save the system value at the fixed point.
                                equilibria(i).F = double([FeqX FeqY]);
                                % Save the equilibrium type.
                                equilibria(i).type = eqType;
                                % Save the stability code.
                                equilibria(i).stability = stability;
                                % Save the system Jacobian at the fixed
                                % point.
                                equilibria(i).J = double(J);
                                % Save the eigenvalues.
                                equilibria(i).lambda = double(lambda);
                                % Save the matrix of eigenvectors.
                                equilibria(i).V = double(V);
                                % Save the matrix of eigenvalues.
                                equilibria(i).D = double(D);

                            end

                        end

                    end

                end

            end

        end

    end

    % Loop through the fixed points.
    for m = 1:numel(equilibria)

        % Check whether the equilibrium points lie outside of the planar
        % region of interest.
        if (equilibria(m).XY(1) < xmin) || ...
                (equilibria(m).XY(2) < ymin) || ...
                (equilibria(m).XY(1) > xmax) || ...
                (equilibria(m).XY(2) > ymax)

            % Replace 
            equilibria(m).XY = [NaN NaN];

            % Decrease the index

        end

    end

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that classifies equilibrium points using the associated
% Jacobian eigenvalues.
function [eqType,stability] = ClassifyEquilibria(lambda,eqSigs)

    % Add the eigenvalues and round the result to the desired significant
    % digit.
    p = round(lambda(1)+lambda(2),eqSigs);

    % Multiply the eigenvalues and round the result to the desired
    % significant digit.
    q = round(lambda(1)*lambda(2),eqSigs);

    % Subtract the eigenvalues, square the result, and round to the desired
    % significant digit.
    delta = round((lambda(1)-lambda(2))^2,eqSigs);

    % Check whether any of the eigenvalues are numerically equivalent to
    % zero.
    if(round(lambda(1),eqSigs) == 0 || round(lambda(2),eqSigs) == 0)

        % Label the fixed point as degenerate.
        eqType = "degenerate equilibrium";

    % Check whether the eigenvalues classify a node.
    elseif(q > 0 && delta >= 0)

        % Label the fixed point as a node.
        eqType = "node";

    % Check whether the eigenvalues classify a saddle.
    elseif(q < 0)

        % Label the fixed point as a saddle.
        eqType = "saddle";

    % Check whether the eigenvalues classify a center.
    elseif(p == 0 && q > 0)

        % Label the fixed point as a center.
        eqType = "center";

    % Otherwise the eigenvalues classify a spiral.
    else

        % Label the fixed point as a spiral.
        eqType = "spiral";

    end

    % Check whether any of the eigenvalues are numerically equivalent to
    % zero.
    if(round(lambda(1),eqSigs) == 0 || round(lambda(2),eqSigs) == 0)

        % Record neither stable nor unstable.
        stability = "n/a";

    % Check whether any of the eigenvalues real parts are numerically
    % equivalent to zero.
    elseif(round(real(lambda(1)),eqSigs) == 0 || round(real(lambda(2)),eqSigs) == 0)

        % Record neither stable nor unstable.
        stability = "n/a";

    % Check whether the eigenvalues classify an asymptotically stable fixed
    % point.
    elseif(p < 0 && q > 0)

        % Record asymptotic stability.
        stability = "a-stable";

    % Check whether the eigenvalues classify a stable fixed point.
    elseif(p <= 0 && q > 0) 

        % Record stability.
        stability = "stable";

    % Otherwise the eigenvalues must classify an unstable fixed point.
    else

        % Record instability.
        stability = "unstable";

    end

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that scans the plane for system nullclines using a numerical
% root finder.
function nullclines = FindNullclinesNumeric(dxdt,dydt,NNullScan,xmin,xmax,ymin,ymax,options)

    % Check whether an eighth input was provided and if it is a structure.
    if (nargin > 7) && ~isa(optsZero,'optim.options.Fsolve')

        % Display an error message and terminate the function.
        error('The optional input must be optimization options for the fsolve numerical root finder.')

    end

    % Check to see if the optimization options object was omitted.
    if nargin < 8

        % Set the default optimization options.
        options = optimoptions('fsolve','FunctionTolerance',1e-10, ...
                    'OptimalityTolerance',1e-8, ...
                    'StepTolerance',1e-6, ...
                    'FiniteDifferenceType','central', ...
                    'MaxFunctionEvaluations',1e3, ...
                    'MaxIterations',1e3);

    end

    % Create an empty output object.
    nullclines = [];

    % Define the horizontal and vertical search values.
    xbnd = linspace(xmin,xmax,NNullScan);
    ybnd = linspace(ymin,ymax,NNullScan);

    % xbnd = logspace(log(xmin+eps)/log(10)-10,log(xmax)/log(10),NNulScan);
    % ybnd = logspace(log(ymin+eps)/log(10)-10,log(ymax)/log(10),NNulScan);

    % Create a grid of ordered pairs.
    [X,Y] = meshgrid(xbnd,ybnd);

    % Transpose the grid coordinate matrices.
    X = X';
    Y = Y';

    % Store the number of elements in the meshgrid matrices.
    elNum = numel(X);

    % Create NaN matrices to hold the nullcline data.
    dxNull = NaN(elNum,2);
    dyNull = NaN(elNum,2);

    % Loop through the meshgrid elements.
    for i = 1:numel(X)

        % Create an initial guess point.
        XY0 = [X(i) Y(i)];

        % Solve the two model equations for their nearby zeros and populate
        % the nullcline matrices.
        dxNull(i,:) = fsolve(dxdt,XY0,options);
        dyNull(i,:) = fsolve(dydt,XY0,options);

    end

    % Store the results in the output structure.
    nullclines.dxNull = dxNull;
    nullclines.dyNull = dyNull;

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that scans the plane for system nullclines using contours.
function nullclines = FindNullclinesContours(dxdt,dydt,NNullScan,xmin,xmax,ymin,ymax)

    % Create an empty output object.
    nullclines = [];

    % Define the horizontal and vertical search values.
    xbnd = linspace(xmin,xmax,NNullScan);
    ybnd = linspace(ymin,ymax,NNullScan);

    % xbnd = logspace(log(xmin+eps)/log(10)-10,log(xmax)/log(10),NNulScan);
    % ybnd = logspace(log(ymin+eps)/log(10)-10,log(ymax)/log(10),NNulScan);

    % Create a grid of ordered pairs.
    [X,Y] = meshgrid(xbnd,ybnd);

    % Construct contours at the zero level for each model equation.
    Cx = contourc(xbnd,ybnd,dxdt(X,Y),[0 0]);
    Cy = contourc(xbnd,ybnd,dydt(X,Y),[0 0]);

    % Return the nullclines structure that contains the contour data.
    nullclines.dxNullC = Cx(:,2:end)';
    nullclines.dyNullC = Cy(:,2:end)';

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that generates system nullclines using a symbolic root finder.
function nullclines = FindNullclinesSymbolic(dxdt,dydt,xmin,xmax,ymin,ymax,var)

    % Check whether a seventh input was provided and if it is neither 'X',
    % "X", 'Y', nor "Y".
    if (nargin > 6) && ~strcmp(var,'X') && ~strcmp(var,'Y')

        % Display an error message and terminate the function.
        error('The optional input must be a string ''X'' or ''Y'' specifying the state variable to initially solve for.')

    end

    % Check to see if the variable string was omitted.
    if nargin < 7

        % Set the variable string to 'X'.
        var = 'X';

    end

    % Create an empty structure object.
    nullclines = [];

    % Define symbolic variables.
    syms X Y

    % Constrain the X and Y symbolic variables based on the phase plane
    % window initially specified.
    assume(X > xmin);
    assume(X < xmax);
    assume(Y > ymin);
    assume(Y < ymax);

    % If X is the variable to solve for, or if no variable was provided,
    % proceed.
    if strcmp(var,'X') == 1
        % Solve the system equations for functions X = X(Y) that produce
        % zeros and store the results.
        nullclines.dxNulloY = solve(dxdt == 0,X);
        nullclines.dyNulloY = solve(dydt == 0,X);

    % Otherwise use Y as the variable to solve for.
    else

        % Solve the system equations for functions Y = Y(X) that produce
        % zeros and store the results.
        nullclines.dxNulloX = solve(dxdt == 0,Y);
        nullclines.dyNulloX = solve(dydt == 0,Y);

    end

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that searches for saddle separatrices.
function seperatrices = FindSaddleSeparatrices(fun,equilibria,tmin,tmax,sepInitStep,odeInt_str,options)

    % Set a flag for no saddle points to true.
    noSaddlesFlag = true;

    % Proceed if there are fixed points.
    if ~isempty(equilibria)

        % Check if there are any saddle points.
        saddleIndices = find([equilibria.type] == "saddle");

        % Change the no saddle flag to false.
        noSaddlesFlag = ~any(saddleIndices);

    end

    % Commence if the no saddle flag is false.
    if ~noSaddlesFlag

        % Find the saddle point separatrices.
        seperatrices = GenerateSaddleSeparatrices(fun,equilibria,saddleIndices,tmin,tmax,sepInitStep,odeInt_str,options);

    else

        % If no saddle points were found, print an error.
        fprintf("No saddle equilibria were found to exist.");

        % Return an empty object.
        seperatrices = [];

    end

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that generates saddle point separatrices.
function seperatrices = GenerateSaddleSeparatrices(fun,equilibria,saddleIndices,tmin,tmax,sepInitStep,odeInt_str,options)

    % Check whether an eighth input was provided and if it is a structure.
    if (nargin > 7) && ~isstruct(options)

        % Display an error message and terminate the function.
        error('The optional input must be an options structure for numerical ODE solvers.')

    end

    % Check to see if the options structure was omitted.
    if nargin < 8

        % Set the default ODE solver options.
        options = odeset('RelTol',1e-8,'AbsTol',1e-10);

    end

    % Create an empty seperatrix object.
    seperatrices = [];

    % Create a character vector for an anonymous function that will perform
    % numerical integration of the planar system.
    odeNumInt_str = "@(odefun,tspan,y0,options) " + odeInt_str + "(odefun,tspan,y0,options)";

    % Convert the string to a numerical function.
    odeNumInt = str2func(odeNumInt_str);

    % Define an index counter.
    i = 0;
    
    % Loop through the saddle points.
    for j = saddleIndices

        % Increase the index counter.
        i = i+1;

        % Store the eigenvalues.
        XYevls = equilibria(j).lambda;

        % Loop through the associated eigenvectors.
        for k = 1:2

            % Exctract the equilibrium point.
            XY = equilibria(j).XY;

            % Scale the eigenvector by a small amount.
            deltaXY0 = (equilibria(j).V(:,k)*sepInitStep)';

            % Create an initial value that is a small step from the
            % equilibrium in the positive direction along the eigenvector. <<--- CHECK IF THESE ARE NEGATIVE WITH NONNEGATIVE ODE OPTION AND THEN REPLACE WITH NAN; BELOW MAKE THE OUTPUT VECTORS MATRTRICES SO THAT OTHER CALCULATIONS STILL WORK.
            XY0p = XY + deltaXY0;

            % Check whether 'NonNegative' was imposed in integration and if
            % any of the positive direction step components would cause a
            % conflict.
            if ~isempty(options.NonNegative) & ...
                                        any(XY0p(options.NonNegative) < 0)

                % Replace the initial condition with NaN.
                XY0p = NaN(1,numel(XY0p));

            end

            % Create an initial value that is a small step from the
            % equilibrium in the negative direction along the eigenvector.
            XY0n = XY - deltaXY0;

            % Check whether 'NonNegative' was imposed in integration and if
            % any of the negative direction step components would cause a
            % conflict.
            if ~isempty(options.NonNegative) & ...
                                        any(XY0n(options.NonNegative) < 0)

                % Replace the initial condition with NaN.
                XY0n = NaN(1,numel(XY0n));

            end

            % Check whether the minimum time is negative and the maximum
            % time is positive.
            if (tmin < 0) && (tmax > 0)

                % Check whether the eigenvector has a negative eigenvalue,
                % making the manifolds stable.
                if XYevls(k) < 0

                    % Solve the system in backward time with the specified
                    % numerical integrator, for the positive and negative
                    % steps respectively.
                    [tsolBp,XYsolBp] = odeNumInt(fun,[0 tmin],XY0p, ...
                                        options);
                    [tsolBn,XYsolBn] = odeNumInt(fun,[0 tmin],XY0n, ...
                                        options);

                    % Store the solution times associated with the positive
                    % step initial condition.
                    SMt1 = tsolBp(end:-1:1);

                    % Store the solution times associated with the negative
                    % step initial condition.
                    SMt2 = tsolBn(end:-1:1);

                    % Store the solution values associated with the
                    % positive step initial condition.
                    SMxy1 = XYsolBp(end:-1:1,:);

                    % Store the solution values associated with the
                    % positive step initial condition.
                    SMxy2 = XYsolBn(end:-1:1,:);

                % Otherwise the manifolds are unstable.
                else

                    % Solve the system in forward time with the specified
                    % numerical integrator, for the positive and negative
                    % steps respectively.
                    [tsolFp,XYsolFp] = odeNumInt(fun,[0 tmax],XY0p, ...
                                        options);
                    [tsolFn,XYsolFn] = odeNumInt(fun,[0 tmax],XY0n, ...
                                        options);

                    % Store the solution times associated with the positive
                    % step initial condition.
                    UMt1 = tsolFp;

                    % Store the solution times associated with the negative
                    % step initial condition.
                    UMt2 = tsolFn;

                    % Store the solution values associated with the
                    % positive step initial condition.
                    UMxy1 = XYsolFp;

                    % Store the solution values associated with the
                    % positive step initial condition.
                    UMxy2 = XYsolFn;

                end

            % Check whether the minimum time is less than the maximum time
            % such that zero does not lie between them.
            elseif tmin < tmax

                % Check whether the eigenvector has a negative eigenvalue,
                % making the manifolds stable.
                if XYevls(k) < 0

                    % Solve the system in forward time with the specified
                    % numerical integrator, for the positive and negative
                    % steps respectively.
                    [tsolFP,XYsolFP] = odeNumInt(fun,[tmax tmin],XY0p, ...
                                        options);
                    [tsolFN,XYsolFN] = odeNumInt(fun,[tmax tmin],XY0n, ...
                                        options);
    
                    % Store the solution times associated with the positive
                    % step initial condition.
                    SMt1 = tsolFP(end:-1:1);

                    % Store the solution times associated with the negative
                    % step initial condition.
                    SMt2 = tsolFN(end:-1:1);

                    % Store the solution values associated with the
                    % positive step initial condition.
                    SMxy1 = XYsolFP(end:-1:1,:);

                    % Store the solution values associated with the
                    % positive step initial condition.
                    SMxy2 = XYsolFN(end:-1:1,:);

                % Otherwise the manifolds are unstable.
                else

                    % Solve the system in backward time with the specified
                    % numerical integrator, for the positive and negative
                    % steps respectively.
                    [tsolFP,XYsolFP] = odeNumInt(fun,[tmin tmax],XY0p, ...
                                        options);
                    [tsolFN,XYsolFN] = odeNumInt(fun,[tmin tmax],XY0n, ...
                                        options);
    
                    % Store the solution times associated with the positive
                    % step initial condition.
                    UMt1 = tsolFP;

                    % Store the solution times associated with the negative
                    % step initial condition.
                    UMt2 = tsolFN;

                    % Store the solution values associated with the
                    % positive step initial condition.
                    UMxy1 = XYsolFP;

                    % Store the solution values associated with the
                    % positive step initial condition.
                    UMxy2 = XYsolFN;

                end

            % Otherwise the minimum and maximum time do not have the
            % expected relationship for numerical integration.
            else

                % Display an error message and terminate the function.
                error('The minimum integration time must be less than the maximum integration time.')

            end

        end

        % Store the time and state variable data for each manifold.
        seperatrices(i).SMt1 = SMt1;
        seperatrices(i).SMxy1 = SMxy1;
        seperatrices(i).SMt2 = SMt2;
        seperatrices(i).SMxy2 = SMxy2;
        seperatrices(i).UMt1 = UMt1;
        seperatrices(i).UMxy1 = UMxy1;
        seperatrices(i).UMt2 = UMt2;
        seperatrices(i).UMxy2 = UMxy2;

    end

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that generates trajectories.
function trajectories = GenerateTrajectories(fun,InitVals,tmin,tmax,odeInt_str,options)

    % Check whether an sixth input was provided and if it is a structure.
    if (nargin > 5) && ~isstruct(options)

        % Display an error message and terminate the function.
        error('The optional input must be an options structure for numerical ODE solvers.')

    end

    % Check to see if the options structure was omitted.
    if nargin < 6

        % Set the default ODE solver options.
        options = odeset('RelTol',1e-8,'AbsTol',1e-10);

    end

    % Create an empty orbit objects.
    trajectories = [];

    % Create a character vector for an anonymous function that will perform
    % numerical integration of the planar system.
    odeNumInt_str = "@(odefun,tspan,y0,options) " + odeInt_str + "(odefun,tspan,y0,options)";

    % Convert the string to a numerical function.
    odeNumInt = str2func(odeNumInt_str);

    % Store the dimensions of the initial conditions matrix.
    dimIVs = size(InitVals);

    % Check whether the matrix of initial values has two rows but not two
    % columns.
    if (dimIVs(1) == 2) && (dimIVs(2) ~= 2)

        % Transpose the matrix.
        InitVals = InitVals';

    % Check whether the matrix of initial values does not have to rows nor
    % two columns.
    elseif ((dimIVs(1) ~= 2) && (dimIVs(2) ~= 2)) || isempty(InitVals)

        % Display an error message and terminate the function.
        error('The matrix of initial values must have two rows or columns.')

    end

    % Loop through the initial values.
    for i = 1:dimIVs(1)

        % Create empty time and state variable objects.
        t = [];
        XY = [];

        % Check whether the minimum time is negative and the maximum
        % time is positive.
        if (tmin < 0) && (tmax > 0)

            % Solve the system with the specified numerical integrator,
            % first in forward time and then in backward time.
            [tsolF,XYsolF] = odeNumInt(fun,[0 tmax],InitVals(i,:), ...
                                options);
            [tsolB,XYsolB] = odeNumInt(fun,[0 tmin],InitVals(i,:), ...
                                options);

            % Store the solution times; omitting the initial time of the
            % backward integration.
            t = [tsolB(end:-1:2); tsolF];

            % Store the solution values; omitting the initial value of the
            % backward integration.
            XY = [XYsolB(end:-1:2,:); XYsolF];

        % Check whether the minimum time is less than the maximum time
        % such that zero does not lie between them.
        elseif tmin < tmax

            % Solve the system with the specified numerical integrator.
            [tsol,XYsol] = odeNumInt(fun,[tmin tmax],InitVals(i,:), ...
                                options);

            % Store the solution times.
            t = tsol;

            % Store the solution values.
            XY = XYsol;

        % Otherwise the minimum and maximum time do not have the
        % expected relationship for numerical integration.
        else

            % Display an error message and terminate the function.
            error('The minimum integration time must be less than the maximum integration time.')

        end

        trajectories(i).t = t;
        trajectories(i).XY = XY;

    end

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that generates the system vector field.
function flows = GenerateVectorField(fun,xmin,xmax,ymin,ymax,xdense,ydense,normalize,normscale)

    % Check whether an eighth input was provided and if it is not
    % 'Normalize' nor 'Default'.
    if (nargin > 7) && ~strcmp(normalize,'Normalize') && ~strcmp(normalize,'Default')

        % Display an error message and terminate the function.
        error('The quiver arrow normalization argument must be a string ''Normalize'' or ''Default'' indicating.')

    end

    % Check whether a ninth input was provided and that it is numerical
    % with nonnegative entries.
    if (nargin > 8) && ((sum(normscale < 0) > 0) || ~isnumeric(normscale))

        % Display an error message and terminate the function.
        error('The arrow normalization scaling factor must be a nonnegative scalar.')

    end

    % Check to see if the arrow scaling option string was omitted.
    if nargin < 8

        % Set the arrow scaling option to 'Default'.
        normalize = 'Default';

    end

    % Check to see if the normalized arrow scaling option was omitted.
    if nargin < 9

        % Set the arrow scaling option to one.
        normscale = 1;

    end

    % Create an empty output structure.
    flows = [];

    % Define the horizontal and vertical meshes for the vector field.
    xQuiv = linspace(xmin,xmax,xdense);
    yQuiv = linspace(ymin,ymax,ydense);

    % Generate the corresponding planar meshgrid.
    [QuivX,QuivY] = meshgrid(xQuiv,yQuiv);

    % Create matrices with NaN entries that will contain the gradient data. 
    QuivU = NaN(size(QuivX));
    QuivV = QuivU;

    % Loop through the number of matrix elements.
    for i = 1:numel(QuivX)

        % Calculate the gradient values using the system equations.
        QuivUV = fun([QuivX(i); QuivY(i)]);

        % Populate the gradient output matrices.
        QuivU(i) = QuivUV(1);
        QuivV(i) = QuivUV(2);

    end

    % Normalize the arrow lengths if specified.
    if strcmp(normalize,'Normalize')

        % Proceed if the normalization scaling input is a numerical vector
        % with two elements.
        if length(normscale) == 2

            % Divide each arrow by its Euclidean norm, and scale the
            % results for the horizontal and vertical directions with their
            % respective scales.
            QuivU = QuivU./sqrt(QuivU.^2+QuivV.^2)*normscale(1);
            QuivV = QuivV./sqrt(QuivU.^2+QuivV.^2)*normscale(2);

        % Otherwise proceed if the normalization scaling input is a numeric
        % scalar.
        else

            % Divide each arrow by its Euclidean norm, and scale the
            % results for the horizontal and vertical directions
            % identically.
            QuivU = QuivU./sqrt(QuivU.^2+QuivV.^2)*normscale;
            QuivV = QuivV./sqrt(QuivU.^2+QuivV.^2)*normscale;

        end

    end

    % Populate the output structure.
    flows.VecFieldX = QuivX;
    flows.VecFieldY = QuivY;
    flows.VecFieldU = QuivU;
    flows.VecFieldV = QuivV;

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Define numerical integrator event functions.
function [value,isterminal,direction] = StopEvent(t,y,negtol,zeroFun,sstol,hmin,hmax,vmin,vmax)

    % Detect when a solution component becomes negative with respect to the
    % tolerance thershold; 
    value = [y(1) < negtol; y(2) < negtol; ...
                norm(zeroFun([y(1) y(2)])) < sstol; ...
                y(1) < hmin; y(1) > hmax; y(2) < vmin; y(2) > vmax];

    % Terminate integration when an event is flagged.
    isterminal = [1; 1; 1; 1; 1; 1; 1];

    % Detect a zero from either direction for negative initial values,
    % decreasing for a steady state, decreasing for horizontal minimum,
    % increasing for horizontal maximum, decreasing for vertical minimum,
    % and increasing for vertical maximum.
    direction = [0; 0; -1; -1; 1; -1; 1];

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Define a horizontal annotation position function.
function [xCoordinates] = xAPF(x,FigPos,xLim)

    % Convert plot coordinates into normalized plot coordinates.
    xCoordinates = FigPos(3)*(x-min(xLim))/diff(xLim)+FigPos(1);

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Define a vertical annotation position function.
function [yCoordinates] = yAPF(y,FigPos,yLim)

    % Convert plot coordinates into normalized plot coordinates.
    yCoordinates = FigPos(4)*(y-min(yLim))/diff(yLim)+FigPos(2);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% This script uses functions that were adapted from MATLAB's Phase Plane app.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MathWorks Educator Content Development Team (2026).
% Phase Plane and Slope Field apps
% (https://github.com/MathWorks-Teaching-Resources/Phase-Plane-and-Slope-Field/releases/tag/v1.2.0),
% GitHub.
%
% Copyright (c) 2023, The MathWorks, Inc.
% All rights reserved.
% 
% Redistribution and use in source and binary forms, with or without
% modification, are permitted provided that the following conditions are
% met:
% 
%     * Redistributions of source code must retain the above copyright
%       notice, this list of conditions and the following disclaimer.
%     * Redistributions in binary form must reproduce the above copyright
%       notice, this list of conditions and the following disclaimer in
%       the documentation and/or other materials provided with the distribution
%     * Neither the name of the The MathWorks, Inc. nor the names
%       of its contributors may be used to endorse or promote products derived
%       from this software without specific prior written permission.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%