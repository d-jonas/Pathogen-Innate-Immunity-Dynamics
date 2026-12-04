%% Set the working directory to the source file location.
cd

%% Set the decimal precision displayed.
format longG % short
format compact

%% Clear the workspace.
clear

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Eestimate Oscillation Periods for a Dimensionless PN-System
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% --------------------------------------------------------------------------------
% Define Model Baseline Parameters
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

% --------------------------------------------------------------------------------
% Write the Model Equations
%% -------------------------------------------------------------------------------
% Define the standard model equations individually.
dxdt = @(t,x) [pars(1)*x(1)*(1-x(1))-pars(2)*x(1)/(1+pars(3)*x(1))-pars(7)*x(1)*x(2); ...
    (pars(5)*x(1)+pars(6)*x(2))/(1+pars(5)*x(1)+pars(6)*x(2))-pars(4)*x(2)];

% --------------------------------------------------------------------------------
% Set Parameter Ranges to Compute Over
%% -------------------------------------------------------------------------------
% Load the lower Hopf bifurcaiton curve data.
load("HB_Curves.mat")

% Subset the data based on desired constraints; the first curve segment
% must have the only first parameter values larger than 125, and the second
% curve segment must not overlap with the first curve segment with respect
% to the first parameter.
% % %% Lower Hopf Biufrcation
% Data1 = Curve1LHB((Curve1LHB(:,1) > 125),:);
% Data2 = Curve2LHB((Curve2LHB(:,1) > Curve1LHB(end,1)),:);

% %% Upper Hopf Biufrcation
Data1 = Curve1UHB((Curve1UHB(:,1) > 125),:);
Data2 = Curve2UHB((Curve2UHB(:,1) > Curve1UHB(end,1)),:);

% Store the Hopf bifurcation curve data, one after the other, as a
% matrix sorted by the first parameter values.
CurveHB = [Data1; Data2];

% Choose a subset of data rows for the impending computation.
% %% Lower Hopf Biufrcation
% PreSubset = CurveHB((CurveHB(:,1) <= 125.22),:);
% Subset = CurveHB([1:30:length(PreSubset) length(PreSubset)],:);
% Subset = CurveHB((125.22 < CurveHB(:,1)) & (CurveHB(:,1) < 200),:);
% Subset = CurveHB((200 <= CurveHB(:,1)),:);

% %% Upper Hopf Biufrcation
% Subset = CurveHB((125 < CurveHB(:,1)) & (CurveHB(:,1) <= 315),:);
Subset = CurveHB((315 < CurveHB(:,1)),:);

% Choose a number of perturbations from every secondary parameter value.
% % %% Lower Hopf Biufrcation
% VertPerts = sort([0 1e-08 1e-05]);
% VertPerts = sort([0 1e-08 1e-06 0.0001 0.01]);
% VertPerts = sort([0 1e-09 1e-08 1e-07 1e-06 1e-05]);

% %% Upper Hopf Biufrcation
% VertPerts = sort([0 1e-05 0.0001 0.001 0.01]);
VertPerts = sort([-0.0001 -1e-05 -1e-06 0 0.001]);

% Construct the final matrix where each first parameter values has
% associated with it the chosen number of perterbations from the second
% parameter, which are stored in the rows.
PertsHB = [Subset(:,1) Subset(:,2)+VertPerts];

% Replicate every first parameter value for each perturbation associated
% with it and store the copies in columns. Transpose the second parameter
% perturbation matrix so that each column is associated with the
% corresponding column of the previously constructed matrix.
Par1 = repmat(PertsHB(:,1)',size(PertsHB,2)-1,1);
Par2 = PertsHB(:,2:end)';
    
% Convert the individual parameter matrices into a unified mesh grid.
mesh = [Par1(:) Par2(:)];

% Calculate the length of the perturbations vector.
PertLength = length(VertPerts);

% --------------------------------------------------------------------------------
% Set the Period Estimating Parameters
%% -------------------------------------------------------------------------------
% Spefcify the model variable names.
varNames = ["P" "N"];
% Spefcify the changing parameter names.
newNames = [parNames(1) parNames(4)];
% Set the number of points when numerically scanning for equilibria.
NEqScan = 5;
% Store the x-window minima in a vector.
xmin = 0;
% Store the x-window maxima in a vector.
xmax = 1;
% Set the y-window minima in a vector.
ymin = 0;
% Set the y-window maxima in a vector.
ymax = 1;
% Set the minimum integration time.
tmin = 0;
% Set the maximum integration time.
tmax = 1e6;
% Set the integration step size.
dt = 0.005;
% Specify the latter percentage of trajectory data to take to check for
% oscillations; this attempts to omit transient dynamics.
tperc = 0.75;
% Set the minimum number of peaks to consider.
npeaks = 3;
% Choose an amplitude size tolerance.
amptol = 1e-8;
% Choose cutoff proportion for analyzing peak sizes.
pkfact = 0.75;
% Set the desired numerical integrator.
integStr = 'ode45';
% Set the period estimation methods to employ.
methds = [1 0 0];
% Specify the numerical integrator options.
optsODE = odeset('RelTol',1e-10,'AbsTol',1e-10,'NonNegative',1:2);
% Set the number of integral continuations.
intcont = 20;
% Specify the numerical zero solver options.
optsZero = optimoptions('fsolve','FunctionTolerance',eps, ...
            'OptimalityTolerance',1e-13, ...
            'StepTolerance',1e-8, ...
            'FiniteDifferenceType','central', ...
            'MaxFunctionEvaluations',1e5, ...
            'MaxIterations',1e5,'Display','final-detailed');
% Declare the period estimator method type, either "nonuniform" or
% "uniform".
perMeth = 'nonuniform';
% If startPool == 1, then start a parallel pool before asscoiated
% computations have been carried out.
startPool = 1;
% Specify the number of parallel workers.
nw = 54;
% If endPool == 1, then terminate any open parallel pool after the
% asscoiated computations have been carried out.
endPool = 1;

% --------------------------------------------------------------------------------
% Construct Relevant Objects
%% -------------------------------------------------------------------------------
% Generate relevant objects for the study.
obj = GenerateObjects(varNames,newNames,mesh,perMeth);

% --------------------------------------------------------------------------------
% Calculate the Oscillation Periods for Each Pair of Mesh Parameters
%% -------------------------------------------------------------------------------
% Create a parallel pool only if one does not exist.
if (isempty(gcp('nocreate')) == 1) && (startPool == 1)

    % Specify the parallel pool (cluster) parameters.
    parpool('local',nw,'IdleTimeout',30)

end

% Continue with setup based on the method.
if strcmp(perMeth,'nonuniform') == 1

    % Store the created object properties as matrices that can be
    % sliced by parfor.
    IVs = obj.IVs;
    Plomb = obj.Plomb;
    NUFFT = obj.NUFFT;
    Peaks = obj.Peaks;
    Maxima = obj.Maxima;
    Minima = obj.Minima;
    Equilibria = obj.Equilibria;
    Types = repmat({'NaN'},length(Plomb),1);
    Stability = Types;
    Rows = Plomb;
    Messages = Types;

else

    % Store the created object properties as matrices that can be
    % sliced by parfor.
    IVs = obj.IVs;
    AC = obj.AC;
    FFT = obj.FFT;
    Peaks = obj.Peaks;
    Maxima = obj.Maxima;
    Minima = obj.Minima;
    Equilibria = obj.Equilibria;
    Types = repmat({'NaN'},length(AC),1);
    Stability = Types;
    Rows = AC;
    Messages = Types;

end

tic()
% Loop through the mesh rows in parallel.
parfor i = 1:length(mesh)

    % Update the model via new parameter substitution.
    mods = GenerateModels(dxdt,pars,parNames,mesh(i,:),newNames);

    % %% THIS CODE BLOCK FINDS FIXED POINTS FOR INITIAL VALUES ----->
    % % Scan for equilibria over a region.
    % eqs = FindPlanarEquilibriaSymbolic(mods.strFun,xmin,xmax,ymin,ymax,'X');
    % 
    % % Store equilibria types and stabilities.
    % eqTypes = arrayfun(@(x) x.type,eqs);
    % eqStable = arrayfun(@(x) x.stability,eqs);
    % 
    % % Save the spirals, saddles, and unstable point indices.
    % spiral = find(startsWith(eqTypes,"spiral"));
    % saddle = find(startsWith(eqTypes,"saddle"));
    % repel = find(startsWith(eqStable,"unstable"));
    % 
    % % Proceed if there are unstable equilibria.
    % if ~isempty(repel)
    % 
    %     % Check for unstable spirals.
    %     if ~isempty(spiral) && ismember(spiral,repel)
    % 
    %         % Induce a small perturbation from the fixed point and store as
    %         % initial values for numerical integration.
    %         % InitVals = eqs(spiral).XY*(1+1e-4);
    %         InitVals = eqs(spiral).XY + 1e-8;
    % 
    %         % Store the fixed point type and stability.
    %         Types{i} = 'spiral';
    %         Stability{i} = 'unstable';
    %         Rows(i) = i;
    % 
    %     % Otherwise proceed if there is a saddle point.
    %     elseif ~isempty(saddle)
    % 
    %         % Induce a small perturbation from the fixed point and
    %         % store as initial values for numerical integration.
    %         InitVals = eqs(saddle).XY + 1e-8;
    % 
    %         % Store the fixed point type and stability.
    %         Types{i} = 'saddle';
    %         Stability{i} = 'unstable';
    %         Rows(i) = i;
    % 
    %     % Otherwise use preset initial conditions.
    %     else
    % 
    %         % Store the initial values.
    %         InitVals = [0.1 0.1];
    % 
    %         % Store the fixed point type and stability.
    %         Types{i} = 'unknown';
    %         Stability{i} = 'stable';
    %         Rows(i) = i;
    % 
    %     end
    % 
    % % Otherwise use preset initial conditions.
    % else
    % 
    %     % Store the initial values.
    %     InitVals = [0.1 0.1];
    % 
    %     % Store the fixed point type and stability.
    %     Types{i} = 'saddle';
    %     Stability{i} = 'unstable';
    %     Rows(i) = i;
    % 
    % end
    % %% THIS CODE BLOCK FINDS FIXED POINTS FOR INITIAL VALUES <-----

    % Store the initial values.
    InitVals = [0.4 0.35];

    % Record the initial values used.
    IVs(i,:) = InitVals;

    % Create an empty object for the trajectory data.
    traj = [];

    % Continue with period estimation if data sampling was nonuniformly
    % spaced.
    if strcmp(perMeth,'nonuniform') == 1

        % Generate solution orbits.
        traj = GenerateTrajectories(mods.odeFun,InitVals,[tmin tmax], ...
            integStr,optsODE);

        % Estimate the orbit period.
        prds = TrajectoryPeriod(mods.odeFun,traj.t,traj.XY,tperc, ...
            npeaks,amptol,pkfact,integStr,methds,optsODE,[],[],intcont);

        % Record the period estimator outputs.
        if methds(3) == 1
            Plomb(i) = prds.Plomb;
        end
        if methds(2) == 1
            NUFFT(i) = prds.NUFFT;
        end
        if methds(1) == 1
            Peaks(i) = prds.Peaks;
        end
        Maxima(i,:) = prds.maxima;
        Minima(i,:) = prds.minima;
        Equilibria(i,:) = prds.equilibrium;
        Messages{i} = prds.message;

    % Continue with period estimation if data sampling was uniformly
    % spaced.
    else

        % Generate solution orbits.
        traj = GenerateTrajectories(mods.odeFun,InitVals,tmin:dt:tmax, ...
            integStr,optsODE);

        % Estimate the orbit period.
        prds = TrajectoryPeriodUniform(mods.odeFun,traj.t,traj.XY, ...
            tperc,npeaks,amptol,pkfact,integStr,methds,optsODE,[],[],...
            intcont);

        % Record the period estimator outputs.
        if methds(3) == 1
            AC(i) = prds.AC;
        end
        if methds(2) == 1
            FFT(i) = prds.FFT;
        end
        if methds(1) == 1
            Peaks(i) = prds.Peaks;
        end
        Maxima(i,:) = prds.maxima;
        Minima(i,:) = prds.minima;
        Equilibria(i,:) = prds.equilibrium;
        Messages{i} = prds.message;

    end

end
TicToc = toc();
TicToc

% End the parallel pool only if end_pool == 1 and there is a parallel pool.
if (endPool == 1) && (isempty(gcp('nocreate')) == 0)

    % Stop the parellel pool.
    delete(gcp('nocreate'));

end

% Continue with period estimation if data sampling was nonuniformly spaced.
if strcmp(perMeth,'nonuniform') == 1

    if sum(methds == 3)
        % Construct a matrix of the various periods estimates.
        Period = [Plomb NUFFT Peaks];
        % Compute the pairwise differences of the three oscillation period 
        % estimates.
        EstDiff = [abs(Plomb-NUFFT) abs(Plomb-Peaks) abs(NUFFT-Peaks)];
        % Find the linear matrix index of the minimum difference in each
        % case.
        [~,PerDiffInd] = min(EstDiff,[],2);
        % Produce a single period estimate per trajectory.
        Periods = nan(size(PerDiffInd));
        for j = 1:length(Periods)
            if PerDiffInd(j) == 1
                Periods(j) = mean([Plomb(j) NUFFT(j)]);
            elseif PerDiffInd(j) == 2
                Periods(j) = mean([Plomb(j) Peaks(j)]);
            else
                Periods(j) = mean([NUFFT(j) Peaks(j)]);
            end
        end
    elseif (methds(1) == 1) & (methds(2) == 1)
        % Construct a matrix of the various periods estimates.
        Period = [NUFFT Peaks];
        % Produce a single period estimate per trajectory.
        Periods = mean(Period,2);
    elseif (methds(1) == 1) & (methds(3) == 1)
        % Construct a matrix of the various periods estimates.
        Period = [Plomb Peaks];
        % Produce a single period estimate per trajectory.
        Periods = mean(Period,2);
    elseif (methds(2) == 1) & (methds(3) == 1)
        % Construct a matrix of the various periods estimates.
        Period = [Plomb NUFFT];
        % Produce a single period estimate per trajectory.
        Periods = mean(Period,2);
    elseif methds(1) == 1
        % Construct a matrix of the various periods estimates.
        Period = Peaks;
        Periods = Period;
    elseif methds(2) == 1
        % Construct a matrix of the various periods estimates.
        Period = NUFFT;
        Periods = Period;
    else
        % Construct a matrix of the various periods estimates.
        Period = Plomb;
        Periods = Period;
    end

    % Display of the orbit period estimates data.
    Display = [(1:length(mesh))' mesh Period];

% Continue with period estimation if data sampling was uniformly spaced.
else

    if sum(methds == 3)
        % Construct a matrix of the various periods estimates.
        Period = [AC FFT Peaks];
        % Compute the pairwise differences of the three oscillation period 
        % estimates.
        EstDiff = [abs(AC-FFT) abs(AC-Peaks) abs(FFT-Peaks)];
        % Find the linear matrix index of the minimum difference in each
        % case.
        [~,PerDiffInd] = min(EstDiff,[],2);
        % Produce a single period estimate per trajectory.
        Periods = nan(size(PerDiffInd));
        for k = 1:length(Periods)
            if PerDiffInd(k) == 1
                Periods(k) = mean([AC(k) FFT(k)]);
            elseif PerDiffInd(k) == 2
                Periods(k) = mean([AC(k) Peaks(k)]);
            else
                Periods(k) = mean([FFT(k) Peaks(k)]);
            end
        end
    elseif (methds(1) == 1) & (methds(2) == 1)
        % Construct a matrix of the various periods estimates.
        Period = [FFT Peaks];
        % Produce a single period estimate per trajectory.
        Periods = mean(Period,2);
    elseif (methds(1) == 1) & (methds(3) == 1)
        % Construct a matrix of the various periods estimates.
        Period = [AC Peaks];
        % Produce a single period estimate per trajectory.
        Periods = mean(Period,2);
    elseif (methds(2) == 1) & (methds(3) == 1)
        % Construct a matrix of the various periods estimates.
        Period = [AC FFT];
        % Produce a single period estimate per trajectory.
        Periods = mean(Period,2);
    elseif methds(1) == 1
        % Construct a matrix of the various periods estimates.
        Period = Peaks;
        Periods = Period;
    elseif methds(2) == 1
        % Construct a matrix of the various periods estimates.
        Period = FFT;
        Periods = Period;
    else
        % Construct a matrix of the various periods estimates.
        Period = AC;
        Periods = Period;
    end

    % Display of the orbit period estimates data.
    Display = [(1:length(mesh))' mesh Period Periods];

end

% Define a vector of block lengths.
Blocks = ones(1,length(Periods)/PertLength)*PertLength;

% Find the jumps in the orders of magnitude of the period estimates per
% predescribed block.
[JumpsInd,~] = DataJumps(Periods,Blocks,[1 0],1);
% [JumpsInd,~] = DataJumps(Periods);

% Attempt to find any NaN entries in the canard explosion point estimates.
JumpsNaN = find(isnan(JumpsInd.Data(:,2)));

% Proceed if any NaN entries are detected in the jumps output.
if ~isempty(JumpsNaN) && (length(JumpsNaN) < length(JumpsInd.Data))

    % Loop through the NaN estimates.
    for l = JumpsNaN'

        % Obtain the row indices of the corresponding block.
        blockNaN = (sum(Blocks(1:l-1))+1):sum(Blocks(1:l));

        % Extract the block row index corresponding to the maximum
        % period estimate.
        [~,MaxInd] = max(Periods(blockNaN));

        % Replace the NaN entry with the updated approximate canard
        % explosion estimate's row index.
        JumpsInd.Data(l,2) = blockNaN(MaxInd);

    end

end

% --------------------------------------------------------------------------------
% Define Functions
%% -------------------------------------------------------------------------------
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that formats the model anonymous numerical function handles
% into various formats used in other phase plane functions.
function models = GenerateModels(dxdt,params,ParNames,NewPars,NewNames)

    % Check whether dxdt is a function handle.
    if ~isa(dxdt,'function_handle')

        % Display an error message and terminate the function.
        error('The ODE model must be coded as a function handle.')

    end

    % Create an empty object in which to save output and another to use
    % within the funciton.
    models = [];

    % Convert the anonymous function ordinary differential equation (ODE)
    % model into a character string.
    mod_str = func2str(dxdt);

    % Copy the function without arguments string.
    sub_str = mod_str;

    % Check whether exactly two inputs were provided, and if the second is
    % numeric and nonempty.
    if (nargin == 2) && isnumeric(params) && ~isempty(params)

        % Store the parameter vector name as a string.
        par_name = inputname(2);

        % Loop through the parameter values.
        for i = 1:length(params)

            % Create a string for the jth parameter.
            par_str = strcat(par_name,'(',num2str(i),')');

            % Check whether the parameter is part of the ith equation.
            if contains(mod_str,par_str)

                % Substitute the string paramter value into the string
                % system terms.
                sub_str = strrep(sub_str,par_str,num2str(params(i), ...
                    '%0.16e'));

            end

        end

    % Otherwise, check if exactly five inputs were provided.
    elseif nargin == 5

        % Store the parameter vector name as a string.
        par_name = inputname(2);

        % Copy the inputted parameters.
        new_pars = params;

        % Change the specified model parameters by looping through the
        % specified string vector of names.
        for i = 1:length(NewPars)

            % Change the parameter value.
            new_pars(ParNames == NewNames(i)) = NewPars(i);

        end

        % Loop through the parameter values.
        for j = 1:length(new_pars)

            % Create a string for the jth parameter.
            par_str = strcat(par_name,'(',num2str(j),')');

            % Check whether the parameter is part of the ith equation.
            if contains(mod_str,par_str)

                % Substitute the string paramter value into the string
                % system terms.
                sub_str = strrep(sub_str,par_str,num2str(new_pars(j), ...
                    '%0.16e'));

            end

        end

    end

    % Create a vector-valued anonymous function handle from the string ODE
    % system for numerical integration.
    odeFun = str2func(sub_str);

    % Try to evalaute dxdt at a point to see if it meets formating
    % requirements.
    try

        % Convert the dxdt anonymous function into a string, and then back
        % into a function.
        mod_Try1 = func2str(odeFun);
        mod_Try2 = str2func(mod_Try1);

        % Substitute exp(pi) into all state variables.
        mod_Try2(1,[exp(pi) exp(pi)]);

    % If any failures occur, proceed.
    catch

        % Display an error message and terminate the function.
        error('A model equation does not meet the expected formatting requirements or a parameter vector was not provided.')

    end

    % Create a vector-valued anonymous function handle for numerical
    % equilibria.
    zeroFun = @(x) odeFun(0,x);

    % Store the models in the output structure.
    models.odeFun = odeFun;
    models.zeroFun = zeroFun;
    models.strFun = sub_str;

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

    % % Construct an empty object to hold the fixed point indices.
    % idx = [];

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
function equilibria = FindPlanarEquilibriaSymbolic(StrModel,xmin,xmax,ymin,ymax,var)

    % Check whether the model was inputted as a string.
    if ~(ischar(StrModel) || isstring(StrModel))

        % Convert the anonymous function ordinary differential equation (ODE)
        % model into a character string.
        StrModel = func2str(StrModel);

    end 

    % Check whether a sixth input was provided and if it is neither 'X',
    % "X", 'Y', nor "Y".
    if (nargin > 5) && ~strcmp(var,'X') && ~strcmp(var,'Y')

        % Display an error message and terminate the function.
        error('The optional input must be a character or string, ''X'' or ''Y'', specifying the state variable to initially solve for.')

    end

    % Check to see if the variable string was omitted.
    if nargin < 6

        % Set the variable string to 'X'.
        var = 'X';

    end

    % Find the string indices at which the commercial ats reside.
    ind_ca = regexp(StrModel,regexptranslate('wildcard','@(*)'));

    % Store the function argument strings.
    fun_arg = StrModel(ind_ca:(ind_ca+5));

    % Store the function variable string.
    fun_var = StrModel(5);

    % Delete the function arguments for each string equation.
    eqs_str = erase(StrModel,fun_arg);

    % Find the string indices at which the left and right hard brackets,
    % and semicolons reside.
    ind_lb = regexp(eqs_str,regexptranslate('wildcard','['));
    ind_rb = regexp(eqs_str,regexptranslate('wildcard',']'));
    ind_sc = regexp(eqs_str,regexptranslate('wildcard',';'));

    % Extract the X-derivative and Y-derivative equation strings.
    dx_str = eqs_str((ind_lb+1):(ind_sc-1));
    dy_str = eqs_str((ind_sc+1):(ind_rb-1));

    % Replace the string ODE variable's first and second elements with X's
    % and Y's respectively for each equation.
    dX_str = replace(dx_str,["x(1)" "x(2)"],["X" "Y"]);
    dY_str = replace(dy_str,["x(1)" "x(2)"],["X" "Y"]);

    % Format strings for each model equation that will be used to generate
    % the system nullclines.
    dX_sym_str = strcat('@(X,Y) ',dX_str);
    dY_sym_str = strcat('@(X,Y) ',dY_str);

    % % Create vector-valued anonymous function handles from the string ODE
    % % system equations for numerical nullclines.
    % dX_fun = str2func(dX_num_str);
    % dY_fun = str2func(dY_num_str);

    % Create symbolic function handles from the string ODE system equations
    % for obtaining symbolic equilibria.
    syms X Y
    dX_sym(X,Y) = str2sym(dX_sym_str);
    dY_sym(X,Y) = str2sym(dY_sym_str);

    % If X is the variable to solve for, or if no variable was provided,
    % proceed.
    if var == 'X'

        % Solve the system equations for functions X = X(Y) that produce
        % zeros.
        dX_zero = solve(dX_sym == 0,X);
        dY_zero = solve(dY_sym == 0,X);

        % Store the number of such function solutions per model equation.
        dX_zero_num = numel(dX_zero);
        dY_zero_num = numel(dY_zero);

        % Commence if both of the equations contain solutions.
        if (dX_zero_num > 0) && (dY_zero_num > 0)

            % Set an index counter, dependent on the loop variables, to
            % zero.
            i = 0;

            % Loop through the number of dXdt solutions.
            for j = 1:dX_zero_num

                % Loop through the number of dYdt solutions.
                for k = 1:dY_zero_num

                    % Set the dXdt and dYdt nullcline functions X(Y) equal
                    % to each other and solve for the solution Y
                    % components.
                    SolY = solve(dX_zero(j) == dY_zero(k),Y);

                    % Remove any imaginary entries.
                    SolY = SolY(imag(SolY) == 0);

                    % Store the number of fixed points.
                    num_fix = numel(SolY);

                    % If an equilibrium point was detected, proceed.
                    if ~isempty(num_fix)

                        % Substitute the Y-component solutions into the
                        % corresponding dXdt nullcline function X(Y) to
                        % obtain the associated solution X components.
                        SolX = subs(dX_zero(j),Y,SolY);

                        % Compute the system Jacobian matrix.
                        Jac = jacobian([dX_sym dY_sym],[X Y]);

                        % Loop through the fixed points.
                        for l = 1:num_fix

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
                                FeqX = subs(dX_sym,[X Y],[SolX(l) SolY(l)]);
                                FeqY = subs(dY_sym,[X Y],[SolX(l) SolY(l)]);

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
        dX_zero = solve(dX_sym == 0,Y);
        dY_zero = solve(dY_sym == 0,Y);

        % Store the number of such function solutions per model equation.
        dX_zero_num = numel(dX_zero);
        dY_zero_num = numel(dY_zero);

        % Commence if both of the equations contain solutions.
        if (dX_zero_num > 0) && (dY_zero_num > 0)

            % Set an index counter, dependent on the loop variables, to
            % zero.
            i = 0;

            % Loop through the number of dXdt solutions.
            for j = 1:dX_zero_num

                % Loop through the number of dYdt solutions.
                for k = 1:dY_zero_num

                    % Set the dXdt and dYdt nullcline functions Y(X) equal
                    % to each other and solve for the solution X
                    % components.
                    SolX = solve(dX_zero(j) == dY_zero(k),X);
                    
                    % Remove any imaginary entries.
                    SolX = SolX(imag(SolX) == 0);

                    % Store the number of fixed points.
                    num_fix = numel(SolX);

                    % If an equilibrium point was detected, proceed.
                    if ~isempty(num_fix)

                        % Substitute the X-component solutions into the
                        % corresponding dXdt nullcline function Y(X) to
                        % obtain the associated solution Y components.
                        SolY = subs(dX_zero(j),X,SolX);

                        % Compute the system Jacobian matrix.
                        Jac = jacobian([dX_sym dY_sym],[X Y]);

                        % Loop through the fixed points.
                        for l = 1:num_fix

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
                                FeqX = subs(dX_sym,[X Y],[SolX(l) SolY(l)]);
                                FeqY = subs(dY_sym,[X Y],[SolX(l) SolY(l)]);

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
% A function that generates trajectories.
function trajectories = GenerateTrajectories(fun,InitVals,times,odeIntStr,options,FlagFP,Threshold)

    % Check to see if the options structure was omitted.
    if (nargin < 5) || isempty(options)

        % Set the default ODE solver options.
        options = odeset('RelTol',1e-8,'AbsTol',1e-10);

    % Check whether a fifth input was provided and if it is a structure.
    elseif (nargin < 6) && ~isstruct(options)

        % Display an error message and terminate the function.
        error('The optional input must be an options structure for numerical ODE solvers.')

    end

    % If an empty vector was provided for the sixth input argument, or it
    % was omitted, set a default value.
    if (nargin < 6) || isempty(FlagFP)

        % Set a default fixed point detection event flag.
        FlagFP = 0;

    % Otherwise check whether the fixed point detection flag is either 0 or
    % 1.
    elseif (nargin < 7) && (FlagFP ~= 0) && (FlagFP ~= 1)

        % Display an error message and terminate the function.
        error('The fixed point detection event function must be flagged with either 0 or 1.')

    end

    % If an empty vector was provided for the seventh input argument, or it
    % was omitted, and fixed point detection was opted for, set a default
    % value.
    if ((nargin < 7) || isempty(FlagFP)) && (FlagFP == 1)

        % Set a default threshold value.
        Threshold = min([options.AbsTol options.RelTol]);

    % Otherwise, if an empty vector was provided for the seventh input
    % argument, or it was omitted, and fixed point detection was not opted
    % for, set a default value.
    elseif ((nargin < 7) || isempty(FlagFP)) && (FlagFP == 0)

        % Set the default threshold value.
        Threshold = [];

    % Otherwise check whether the fixed point detection threshold is a
    % number greater than 0.
    elseif (nargin < 8) && (Threshold <= 0)

        % Display an error message and terminate the function.
        error('The fixed point detection threshold must be a positive number.')

    end

    % Create an empty orbit object.
    trajectories = [];

    % Create a character vector for an anonymous function that will perform
    % numerical integration of the planar system.
    odeNumInt_str = strcat('@(odefun,times,y0,options) ',odeIntStr,'(odefun,times,y0,options)');

    % Convert the string to a numerical function.
    odeNumInt = str2func(odeNumInt_str);

    % Compute a fixed point threshold.

    % Define a steady state detection event function.
    function [position,isterminal,direction] = EventsFunction(t,y)

        % Define the quantity that needs to reach zero.
        position = norm(fun(0,y))-Threshold;

        % Halt integration when a zero is detected.
        isterminal = 1;

        % The zero can be approached from above or below.
        direction = 0;

    end

    % Proceed if fixed point detection was desired.
    if FlagFP == 1

        % Include the event function in the numerical ODE solver's options.
        options.Events = @EventsFunction;

    end

    % Perform the numerical integration and 
    [t,XY] = odeNumInt(fun,times,InitVals,options);

    % Store the time and state variable outputs.
    trajectories.t = t;
    trajectories.XY = XY;

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that produces many needed objects.
function objects = GenerateObjects(VarNames,NewNames,mesh,Method)

    % Check whether the meshgrid has the correct dimensions.
    if  size(mesh,2) ~= length(NewNames)

        % Display an error message and terminate the function.
        error('The mesh grid of parameters to be varied must have a column corresponding to each parameter.')

    end

    % Create an empty structure object.
    objects = [];

    % Store the state variable names.
    objects.StateNames = VarNames;

    % Calculate the number of state variables.
    NumVar = length(VarNames);

    % Create a vector of initial condition names based on the specified
    % state variable labels.
    objects.IVnames = strings(1,NumVar);

    % Loop through the variable names.
    for i = 1:NumVar
    
        % Concatenate each state variable with a zero character and store
        % it.
        objects.IVnames(i) = strcat(VarNames{i},'0');
    
    end

    % Compute the number of mesh rows.
    MeshRow = length(mesh);

    % Create a matrix of NaN values to store the numerical integration
    % initial values.
    objects.IVs = nan(MeshRow,NumVar);
    
    % Proceed for use of a nonuniformly sampled signal period estimation
    % method if the argument is not included.
    if (nargin < 4)

        % Create a matrix of NaN values to store the system oscillation 
        % eriod estimates for each estimation method.
        objects.Plomb = nan(MeshRow,1);
        objects.NUFFT = nan(MeshRow,1);
        objects.Peaks = nan(MeshRow,1);

        % Create a matrix of NaN values to store the system's extreme state
        % variable values obtained via integration, and another to store
        % fixed point values.
        objects.Maxima = nan(MeshRow,NumVar);
        objects.Minima = nan(MeshRow,NumVar);
        objects.Equilibria = nan(MeshRow,NumVar);

    % Proceed for use of a nonuniformly sampled signal period estimation
    % method if the argument is empty.
    elseif isempty(Method)

        % Create a matrix of NaN values to store the system oscillation
        % period estimates for each estimation method.
        objects.Plomb = nan(MeshRow,1);
        objects.NUFFT = nan(MeshRow,1);
        objects.Peaks = nan(MeshRow,1);

        % Create a matrix of NaN values to store the system's extreme state
        % variable values obtained via integration, and another to store
        % fixed point values.
        objects.Maxima = nan(MeshRow,NumVar);
        objects.Minima = nan(MeshRow,NumVar);
        objects.Equilibria = nan(MeshRow,NumVar);

    % Proceed for use of a nonuniformly sampled signal period estimation
    % method.
    elseif strcmp(Method,'nonuniform') == 1

        % Create a matrix of NaN values to store the system oscillation period
        % estimates for each estimation method.
        objects.Plomb = nan(MeshRow,1);
        objects.NUFFT = nan(MeshRow,1);
        objects.Peaks = nan(MeshRow,1);

        % Create a matrix of NaN values to store the system's extreme state
        % variable values obtained via integration, and another to store
        % fixed point values.
        objects.Maxima = nan(MeshRow,NumVar);
        objects.Minima = nan(MeshRow,NumVar);
        objects.Equilibria = nan(MeshRow,NumVar);

    % Proceed for use of a uniformly sampled signal period estimation
    % method data.
    elseif strcmp(Method,'uniform') == 1

        % Create a matrix of NaN values to store the system oscillation
        % period estimates for each estimation method.
        objects.AC = nan(MeshRow,1);
        objects.FFT = nan(MeshRow,1);
        objects.Peaks = nan(MeshRow,1);

        % Create a matrix of NaN values to store the system's extreme state
        % variable values obtained via integration, and another to store
        % fixed point values.
        objects.Maxima = nan(MeshRow,NumVar);
        objects.Minima = nan(MeshRow,NumVar);
        objects.Equilibria = nan(MeshRow,NumVar);

    end

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that estimates an orbit period with uniformly sampled data.
function periods = TrajectoryPeriodUniform(fun,times,solutions,tPercent,numPeaks,ampTolerance,peakFactor,odeIntStr,Methods,options,FlagFP,Threshold,contInt)

    % Calculate the number of time and solution points.
    NumTime = length(times);
    NumSol = length(solutions);

    % Create a cell array that contains all ode solvers that are part of
    % Matlab as of February 2025.
    odesML = {'ode45' 'ode23' 'ode78' 'ode89' 'ode113' 'ode15s' ...
        'ode23s' 'ode23t' 'ode23tb' 'ode15i'};

    % % % % Check whether the function arguments have the correct classes.
    % The ODE system.
    if ~isa(fun,'function_handle')

        % Display an error message and terminate the function.
        error('The ODE system must be a function handle.')

    end

    % The observation times.
    if ~isnumeric(times) || (sum(size(times) == 1) ~= 1)

        % Display an error message and terminate the function.
        error('The observation times must be a numeric vector.')

    end

    % The solution data.
    if ~isnumeric(solutions) || (NumSol ~= NumTime)

        % Display an error message and terminate the function.
        error('The solution observations must be a numeric array with the same length as the time vector.')

    end

    % If an empty vector was provided for the fourth input argument, or it
    % was omitted, set a default value.
    if (nargin < 4) || isempty(tPercent)

        % Utilize the entire signal.
        tPercent = 1;

    % Otherwise check whether the latter percentage of solution data to
    % consider is an element of the interval (0,1].
    elseif (nargin < 5) && ((tPercent <= 0) || (tPercent > 1))

        % Display an error message and terminate the function.
        error('The latter percentage of data to be considered must belong to the interval (0,1].')

    end

    % If an empty vector was provided for the fifth input argument, or it
    % was omitted, set a default value.
    if (nargin < 5) || isempty(numPeaks)

        % Require at least three peaks.
        numPeaks = 3;

    % Check whether the number of normalized oscillation peaks required is
    % an integer greater than 1.
    elseif (nargin < 6) && (mod(numPeaks,1) ~= 0) && (numPeaks < 2)

        % Display an error message and terminate the function.
        error('The minimum number of normalized oscillation peaks needed to estimate the period must be an integer greater than 1.')

    end

    % If an empty vector was provided for the sixth input argument, or it
    % was omitted, set a default value.
    if (nargin < 6) || isempty(ampTolerance)

        % Only consider normalized oscillations with an amplitudes greater
        % than or equal to 1e-7.
        ampTolerance = 1e-7;

    % Check whether the minimum normalized oscillation amplitude to be
    % considered is positive.
    elseif (nargin < 7) && (ampTolerance <= 0)

        % Display an error message and terminate the function.
        error('The minimum acceptable amplitude size in considering oscillations must be positive.')

    end

    % If an empty vector was provided for the fourth input argument, or it
    % was omitted, set a default value.
    if (nargin < 7) || isempty(peakFactor)

        % Utilize the entire signal.
        peakFactor = 0.85;

    % Otherwise check whether the latter percentage of solution data to
    % consider is an element of the interval (0,1].
    elseif (nargin < 8) && ((peakFactor <= 0) || (peakFactor > 1))

        % Display an error message and terminate the function.
        error('The scaling factor that determines which peaks to consider must belong to the interval (0,1].')

    end

    % If an empty vector was provided for the seventh input argument, or it
    % was omitted, set a default value.
    if (nargin < 8) || isempty(odeIntStr)

        % Default to using the ode45 numerical integrator.
        odeIntStr = 'ode45';

    % Check whether the chosen numerical ODE integrator is one included in
    % Matlab.
    elseif (nargin < 9) && ~ismember(odeIntStr,odesML)

        % Display an error message and terminate the function.
        error('The numerical ODE integrator must be one included in Matlab.')

    end

    % If an empty vector was provided for the seventh input argument, or it
    % was omitted, set a default value.
    if (nargin < 9) || isempty(Methods)

        % Default to using using only the distances between peaks.
        Methods = [1 0 0];

    % Check whether the period estimation method flags are coded as ones or
    % zeros.
    elseif (nargin < 10) && (sum(ismember(Methods,[0 1])) ~= 3)

        % Display an error message and terminate the function.
        error('The entries of the period estimation methods vector must contain only zeros or ones.')

    end

    % If an empty vector was provided for the eighth input argument, or it
    % was omitted, set a default value.
    if (nargin < 10) || isempty(options)

        % Set the default ODE solver options.
        options = odeset('RelTol',1e-3,'AbsTol',1e-6);

    end

    % If an empty vector was provided for the sixth input argument, or it
    % was omitted, set a default value.
    if (nargin < 11) || isempty(FlagFP)

        % Do not set a fixed point detection event function.
        FlagFP = 0;

    % Otherwise check whether the fixed point detection flag is either 0 or
    % 1.
    elseif (nargin < 12) && (FlagFP ~= 0) && (FlagFP ~= 1)

        % Display an error message and terminate the function.
        error('The fixed point detection event function must be flagged with either 0 or 1.')

    end

    % If an empty vector was provided for the seventh input argument, or it
    % was omitted, and fixed point detection was opted for, set a default
    % value.
    if ((nargin < 12) || isempty(FlagFP)) && (FlagFP == 1)

        % Set a default threshold value.
        Threshold = min([options.AbsTol options.RelTol]);

    % Otherwise, if an empty vector was provided for the seventh input
    % argument, or it was omitted, and fixed point detection was not opted
    % for, set a default value.
    elseif ((nargin < 12) || isempty(FlagFP)) && (FlagFP == 0)

        % Set the default threshold value.
        Threshold = [];

    % Otherwise check whether the fixed point detection threshold is a
    % number greater than 0.
    elseif (nargin < 13) && (Threshold <= 0)

        % Display an error message and terminate the function.
        error('The fixed point detection threshold must be a positive number.')

    end

    % If an empty vector was provided for the ninth input argument, or it
    % was omitted, set a default value.
    if (nargin < 13) || isempty(contInt)

        % Do not continue integration.
        contInt = 0;

    % Check whether the number of numerical integration continuations is a
    % nonnegative integer.
    elseif (nargin < 14) && (mod(contInt,1) ~= 0) && (contInt >= 0)

        % Display an error message and terminate the function.
        error('The number of additional integrations must be a nonnegative integer.')

    end

    % Check whether the fourth input argument is a numeric scalar.
    if (nargin < 5) && ~isempty(tPercent) && (~isnumeric(tPercent) || (length(tPercent) > 1))

        % If not, display an error message and terminate the function.
        error('The latter percentage of data to be considered must be a numeric scalar.')

    end

    % Check whether the fifth input argument is a numeric scalar.
    if (nargin < 6) && ~isempty(numPeaks) && (~isnumeric(numPeaks) || (length(numPeaks) > 1))

        % If not, display an error message and terminate the function.
        error('The minimum number of normalized oscillation peaks needed must be a numeric scalar.')

    end

    % Check whether the sixth input argument is a numeric scalar.
    if (nargin < 7) && ~isempty(ampTolerance) && (~isnumeric(ampTolerance) || (length(ampTolerance) > 1))

        % If not, display an error message and terminate the function.
        error('The minimum acceptable amplitude size must be a numeric scalar.')

    end

    % Check whether the seventh input argument is a numeric scalar.
    if (nargin < 8) && ~isempty(peakFactor) && (~isnumeric(peakFactor) || (length(peakFactor) > 1))

        % If not, display an error message and terminate the function.
        error('The scaling factor that determines which peaks to consider must be a numeric scalar.')

    end

    % Check whether the eighth input argument is a character or string
    % vector.
    if (nargin < 9) && (~ischar(odeIntStr) || ~isstring(odeIntStr))

        % If not, display an error message and terminate the function.
        error('The numerical ODE integrator function handle must be specified by name as a character or string vector.')

    end

    % Check whether the ninth input argument is a numerical vector of
    % three elements.
    if (nargin < 10) && ~isempty(Methods) && (~isnumeric(Methods) || (length(Methods) ~= 3))

        % If not, display an error message and terminate the function.
        error('The period estimation method flags vector must be a numeric vector with three entries.')

    end

    % Check whether the tenth input argument is an object.
    if (nargin < 11) && ~isstruct(options)

        % If not, display an error message and terminate the function.
        error('The numerical ODE integrator options must be a structure for numerical ODE solvers.')

    end

    % Check whether the eleventh input argument is a numeric scalar.
    if (nargin < 12) && ~isempty(FlagFP) && (~isnumeric(FlagFP) || (length(FlagFP) > 1))

        % If not, display an error message and terminate the function.
        error('The fixed point detection flag must be a numeric scalar.')

    end

    % Check whether the twelfth input argument is a numeric scalar.
    if (nargin < 13) && ~isempty(Threshold) && (~isnumeric(Threshold) || (length(Threshold) > 1))

        % If not, display an error message and terminate the function.
        error('The fixed point detection threshold msut be a numeric scalar.')

    end

    % Check whether the thirteenth input argument is a numeric scalar.
    if (nargin < 14) && ~isempty(contInt) && (~isnumeric(contInt) || (length(contInt) > 1))

        % If not, display an error message and terminate the function.
        error('The maximum number of integration continuations must be a numeric scalar.')

    end

    % Check whether the solution matrix has the correct dimensions.
    if  size(solutions,1) ~= NumTime

        % Transpose the solution matrix so that the columns correspond to
        % the state variables.
        solutions = solutions';

    end

    % Create an empty output object.
    periods = [];

    % % Store the outcome of searching for a fixed point event flag within
    % % the subsequent data.
    % fpfl = sum(~isnan(out(:,8-4)));

    % Find the index of the start of the specified latter percent of the
    % data.
    LatInd = round((1-tPercent)*NumTime)+1;

    % Create vectors that hold the latter percent of data times and values.
    LatTime = times(LatInd:end);
    LatSols = solutions(LatInd:end,:);

    % Compute the norms of the latter solution points.
    LatNorm = arrayfun(@(idx) norm(solutions(idx,:)),(LatInd:NumTime).');

    % Find the minimum and maximum values of the norms.
    MinLatNorm = min(LatNorm);
    MaxLatNorm = max(LatNorm);

    % Store the value of the difference between the minimum and maximum
    % norm values.
    HeightLatNorm = MaxLatNorm-MinLatNorm;

    % If the difference between extreme norm values is larger than a
    % thershold, or additional integration is called for, then estimate the
    % oscillation periods.
    if (HeightLatNorm >= ampTolerance) || (contInt > 0)

        % Store the initial integration final time.
        tFinal = times(end);

        % Calculate the initial integration timestep.
        dt = times(2)-times(1);

        % Check whether additional integration is required.
        if contInt > 0

            % Define a flag that when 0 indicates no period has been
            % estimated, while when 1 indicates otherwise.
            perFound = 0;
    
            % Copy the final integration time.
            NextTimes = tFinal;

            % Copy the difference between the minimum and maximum norm
            % values.
            DifExtNorm = HeightLatNorm;

            % Identify any norm peaks that are within a chosen fraction of
            % the maximum value.
            MaxPks = findpeaks(LatNorm,'MinPeakHeight', ...
                MaxLatNorm*peakFactor);
    
            % Loop through the maximum number of extra intigrations plus
            % one; the extra count is necessary as conditions for
            % estimating an oscillation period are checked before
            % integration continuation begins.
            for i = 1:(contInt+1)

                % Check whether the difference between the maximum and
                % minimum norm values is greater than the chosen amplitude
                % size threshold, and at least as many peaks exist as the
                % prescribed number; if met, proceed to estimate the
                % oscillation period.
                if (DifExtNorm >= ampTolerance) && (length(MaxPks) >= numPeaks)

                    % Find the number of latter times.
                    NumLatTime = length(LatTime);

                    % Check whether the the vector of norms has an odd
                    % number of elements.
                    if mod(length(LatNorm),2) ~= 0

                        % Remove the first times and norms elements to
                        % produce vectors with even lengths.
                        LatNorm = LatNorm(2:end);
                        LatTime = LatTime(2:end);

                        % Adjust the number of latter times.
                        NumLatTime = NumLatTime-1;

                    end

                    % Remove the mean from the solution norms data in order
                    % to show the oscillations more clearly.
                    data = LatNorm-mean(LatNorm);

                    % Proceed if an autocorrelation estimate was flagged.
                    if Methods(3) == 1
                        
                        % Compute the order of magnitude of the total
                        % integration's final time, reduce it by 1, and use
                        % it as a power of ten, then divide by the
                        % integration output sampling frequency to obtain
                        % the number of samples over a window of time used
                        % to restrict the positive and negative
                        % autocorrelation lags.
                        tFinalOM = floor(log(abs(LatTime(end))+1e-9)/log(10));
                        LagWidthAC = round((10^(tFinalOM-1))/dt); % <- REDUCE BY 2 INSTEAD OF 1 IF ERRORS
    
                        % Calculate the autocorrelation of the solution
                        % norms with the mean removed, such that it is
                        % unity at zero lag, and the lags are restricted as
                        % above.
                        [autocor,~] = xcorr(data,LagWidthAC,'coeff');
    
                        % Find the peak indices of the autocorrelation
                        % output.
                        [~,LocAC] = findpeaks(autocor);
    
                        % Compute the mean of the differences between
                        % nieghboring autocorrelation peaks and multiply
                        % the result by the integration step size; this
                        % scales back the result into the original units.
                        PeriodAC = mean(diff(LocAC))*dt;

                    % Otherwise autocorrelation is not employed.
                    else

                        % Return an empty object.
                        PeriodAC = [];

                    end

                    % Proceed if a Fast Fourier Transform estimate was
                    % flagged.
                    if Methods(2) == 1
    
                        % Window the data using a Hanning function, which
                        % has a sinusoidal shape that attains a zero value
                        % on both ends.
                        WinDat = data.*hann(NumLatTime,'periodic');
    
                        % Identify a new signal length that is larger than
                        % the number of orbit points and also a power of 2;
                        % this will improve performance with the FFT
                        % algorithm and pad the trajectory data with
                        % trailing zeros.
                        LengthFFT = 2^(nextpow2(NumLatTime)+3);
    
                        % Calculate the half of the new input length.
                        HalfFFT = LengthFFT/2;
    
                        % Create the frequency vector of the norms data.
                        FreqDom = (0:HalfFFT)/dt/LengthFFT;
    
                        % Find the number of zeros needed to symmetrically
                        % pad the data.
                        ZeroPad = HalfFFT-NumLatTime/2;
    
                        % Manually pad the data with an equal amount of
                        % zeros on both sides of it. Note that Matlab's
                        % included implementation of padding simply trails
                        % zeros at the end of the data instead of
                        % symmetrically placing them on both sides.
                        PadData = [zeros(ZeroPad,1); WinDat; ...
                            zeros(ZeroPad,1)];
    
                        % Compute the Fast Fourier Transform of the
                        % solution norms.
                        DataFFT = fft(PadData);
    
                        % Calculate the two-sided power spectrum.
                        PowSpec2 = (abs(DataFFT).^2)/LengthFFT;
    
                        % Due to the symmetry produced by the real-value
                        % data, obtain the single-sided power spectrum
                        % using the first half of the total spectrum
                        % values.
                        PowSpec1 = PowSpec2(1:(HalfFFT+1));
                        PowSpec1(2:(end-1)) = 2*PowSpec1(2:(end-1));
                        
                        % Find the index of the maximum power frequency.
                        [~,FreqInd] = max(PowSpec1);
    
                        % Produce potential oscillation periods from the
                        % frequencies.
                        OscPerEsts = 1./FreqDom;
    
                        % Estimate the oscillation period.
                        PeriodFFT = OscPerEsts(FreqInd);

                    % Otherwise Fast Fourier Transform is not employed.
                    else

                        % Return an empty object.
                        PeriodFFT = [];

                    end

                    % Proceed if a distances betweeen peaks estimate was
                    % flagged.
                    if Methods(1) == 1

                        % For the vector indices of norm data with the mean
                        % removed, find peaks that lie within a chosen
                        % percentage of the maximum peak height.
                        [~,locPks] = findpeaks(data,'MinPeakHeight', ...
                            max(data)*peakFactor);
    
                        % Find the mean of the differences between the
                        % times at which the norm peaks occur; thisprovides
                        % an additional estimate for the period using
                        % distances between maxima.
                        PeriodPks = mean(diff(LatTime(locPks)));

                    % Otherwise distances betweeen peaks is not employed.
                    else

                        % Return an empty object.
                        PeriodPks = [];

                    end

                    % Record the period estimates.
                    periods.AC = PeriodAC;
                    periods.FFT = PeriodFFT;
                    periods.Peaks = PeriodPks;
    
                    % Record the state variable maxima.
                    periods.maxima = max(LatSols);
    
                    % Record the state variable minima.
                    periods.minima = min(LatSols);
    
                    % Record nans for the equilibrium.
                    periods.equilibrium = nan(size(LatSols(1,:)));
    
                    % Record an informational message.
                    periods.message = ['Period successfully estimated after ' num2str(i-1) ' continuations.'];

                    % Set the period estimation success flag to 1.
                    perFound = 1;

                    % Break the loop when the conditions are met.
                    break

                end

                % Check whether the loop surpassed the number of
                % continuations specified.
                if i > contInt

                    % Break the loop when the conditions are met.
                    break

                end

                % Find the difference between the last and first initial
                % integration times.
                tSpan = round(tFinal - times(1));

                % Find the subsequent interval of integration.
                NextTimes = NextTimes(end):dt:(NextTimes(end)+tSpan);
    
                % Extend the orbit in forward time.
                NextSols = GenerateTrajectories(fun,solutions(end,:), ...
                    NextTimes,odeIntStr,options);

                % Compute the norms of the subsequent solution points.
                NextNorms = arrayfun(@(idx) norm(NextSols.XY(idx,:)), ...
                    (1:NumTime).');
    
                % Concatenate the unique integration times, orbit values,
                % and the norms of the solution points.
                LatTime = [LatTime; NextSols.t(2:end)];
                LatSols = [LatSols; NextSols.XY(2:end,:)];
                LatNorm = [LatNorm; NextNorms(2:end)];
    
                % Find the minimum and maximum values of the norms.
                MinNorm = min(LatNorm);
                MaxNorm = max(LatNorm);

                % Calculate the difference between norm extreme values.
                DifExtNorm = MaxNorm-MinNorm;

                % Identify any norm peaks that are within a chosen fraction
                % of the maximum value.
                MaxPks = findpeaks(LatNorm,'MinPeakHeight', ...
                    MaxNorm*peakFactor);

            end

            % If no period was found, then there are no oscillations
            % detected and the system is assumed to be near equilibrium.
            if perFound == 0

                % Check whether both the minimum amplitude and number of
                % peaks requirements were not met.
                if (DifExtNorm < ampTolerance) && (length(MaxPks) < numPeaks)
    
                    % Proceed if an autocorrelation estimate was flagged.
                    if Methods(3) == 1

                        % Record a zero period for the estimation method.
                        periods.AC = 0;

                    % Otherwise autocorrelation is not employed.
                    else

                        % Return an empty object.
                        periods.AC = [];

                    end
    
                    % Proceed if a Fast Fourier Transform estimate was
                    % flagged.
                    if Methods(2) == 1

                        % Record a zero period for the estimation method.
                        periods.FFT = 0;

                    % Otherwise Fast Fourier Transform is not employed.
                    else

                        % Return an empty object.
                        periods.FFT = [];

                    end

                    % Proceed if a distances betweeen peaks estimate was
                    % flagged.
                    if Methods(1) == 1

                        % Record a zero period for the estimation method.
                        periods.Peaks = 0;

                    % Otherwise distances betweeen peaks is not employed.
                    else

                        % Return an empty object.
                        periods.Peaks = [];

                    end
        
                    % Record the state variable maxima.
                    periods.maxima = max(LatSols);
        
                    % Record the state variable minima.
                    periods.minima = min(LatSols);
        
                    % Record the final latter-trajectory values for the
                    % fixed point.
                    periods.equilibrium = LatSols(end,:);
        
                    % Record an informational message.
                    periods.message = 'Minimum amplitude tolerance and number of peaks not met.';

                % Check whether only the minimum amplitude requirement was
                % not met.
                elseif DifExtNorm < ampTolerance

                    % Proceed if an autocorrelation estimate was flagged.
                    if Methods(3) == 1

                        % Record a zero period for the estimation method.
                        periods.AC = 0;

                    % Otherwise autocorrelation is not employed.
                    else

                        % Return an empty object.
                        periods.AC = [];

                    end
    
                    % Proceed if a Fast Fourier Transform estimate was
                    % flagged.
                    if Methods(2) == 1

                        % Record a zero period for the estimation method.
                        periods.FFT = 0;

                    % Otherwise Fast Fourier Transform is not employed.
                    else

                        % Return an empty object.
                        periods.FFT = [];

                    end

                    % Proceed if a distances betweeen peaks estimate was
                    % flagged.
                    if Methods(1) == 1

                        % Record a zero period for the estimation method.
                        periods.Peaks = 0;

                    % Otherwise distances betweeen peaks is not employed.
                    else

                        % Return an empty object.
                        periods.Peaks = [];

                    end
        
                    % Record the state variable maxima.
                    periods.maxima = max(LatSols);
        
                    % Record the state variable minima.
                    periods.minima = min(LatSols);
        
                    % Record the final latter-trajectory values for the
                    % fixed point.
                    periods.equilibrium = LatSols(end,:);
        
                    % Record an informational message.
                    periods.message = 'Minimum amplitude tolerance not met.';

                % Otherwise only the minimum number of peaks requirement
                % was not met.
                else

                    % Proceed if an autocorrelation estimate was flagged.
                    if Methods(3) == 1

                        % Record a zero period for the estimation method.
                        periods.AC = 0;

                    % Otherwise autocorrelation is not employed.
                    else

                        % Return an empty object.
                        periods.AC = [];

                    end
    
                    % Proceed if a Fast Fourier Transform estimate was
                    % flagged.
                    if Methods(2) == 1

                        % Record a zero period for the estimation method.
                        periods.FFT = 0;

                    % Otherwise Fast Fourier Transform is not employed.
                    else

                        % Return an empty object.
                        periods.FFT = [];

                    end

                    % Proceed if a distances betweeen peaks estimate was
                    % flagged.
                    if Methods(1) == 1

                        % Record a zero period for the estimation method.
                        periods.Peaks = 0;

                    % Otherwise distances betweeen peaks is not employed.
                    else

                        % Return an empty object.
                        periods.Peaks = [];

                    end
        
                    % Record the state variable maxima.
                    periods.maxima = max(LatSols);
        
                    % Record the state variable minima.
                    periods.minima = min(LatSols);
        
                    % Record the final latter-trajectory values for the
                    % fixed point.
                    periods.equilibrium = LatSols(end,:);
        
                    % Record an informational message.
                    periods.message = 'Minimum number of peaks not met.';

                end
    
            end

        % Otherwise, no integration continuations are demanded so continue
        % to estimating the oscillation period.
        else
    
            % Identify any norm peaks that are within a chosen fraction of
            % the maximum value.
            MaxPks = findpeaks(LatNorm,'MinPeakHeight', ...
                MaxLatNorm*peakFactor);
    
            % Check whether the difference between the maximum and
            % minimum norm values is greater than the chosen amplitude
            % size threshold, and at least as many peaks exist as the
            % prescribed number; if met, proceed to estimate the
            % oscillation period.
            if length(MaxPks) >= numPeaks
    
                % Check whether the the vector of norms has an odd
                % number of elements.
                if mod(length(LatNorm),2) ~= 0
    
                    % Remove the first times and norms elements to
                    % produce vectors with even lengths.
                    LatNorm = LatNorm(2:end);
                    LatTime = LatTime(2:end);
    
                end
    
                % Find the number of latter times.
                NumLatTime = length(LatTime);
    
                % Remove the mean from the solution norms data in order
                % to show the oscillations more clearly.
                data = LatNorm-mean(LatNorm);

                % Proceed if an autocorrelation estimate was flagged.
                if Methods(3) == 1

                    % Compute the order of magnitude of the total
                    % integration's final time, reduce it by 1, and use it
                    % as a power of ten, then divide by the integration
                    % output sampling frequency to obtain the number of
                    % samples over a window of time used to restrict the
                    % positive and negative autocorrelation lags.
                    tFinalOM = floor(log(abs(LatTime(end))+1e-9)/log(10));
                    LagWidthAC = round((10^(tFinalOM-1))/dt); % <- REDUCE BY 2 INSTEAD OF 1 IF ERRORS
    
                    % Calculate the autocorrelation of the solution norms
                    % with the mean removed, such that it is unity at zero
                    % lag, and the lags are restricted as above.
                    [autocor,~] = xcorr(data,LagWidthAC,'coeff');
    
                    % Find the peak indices of the autocorrelation output.
                    [~,LocAC] = findpeaks(autocor);
    
                    % Compute the mean of the differences between
                    % nieghboring autocorrelation peaks and multiply the
                    % result by the integration step size; this scales
                    % back the result into the original units.
                    PeriodAC = mean(diff(LocAC))*dt;

                % Otherwise autocorrelation is not employed.
                else

                    % Return an empty object.
                    PeriodAC = [];

                end

                % Proceed if a Fast Fourier Transform estimate was
                % flagged.
                if Methods(2) == 1

                    % Window the data using a Hanning function, which has a
                    % sinusoidal shape that attains a zero value on both
                    % ends.
                    WinDat = data.*hann(NumLatTime,'periodic');
    
                    % Identify a new signal length that is larger than the
                    % number of orbit points and also a power of 2; this
                    % will improve performance with the FFT algorithm and
                    % pad the trajectory data with trailing zeros.
                    LengthFFT = 2^(nextpow2(NumLatTime)+3);
    
                    % Calculate the half of the new input length.
                    HalfFFT = LengthFFT/2;
    
                    % Create the frequency vector of the norms data.
                    FreqDom = (0:HalfFFT)/dt/LengthFFT;
    
                    % Find the number of zeros needed to symmetrically pad
                    % the data.
                    ZeroPad = HalfFFT-NumLatTime/2;
    
                    % Manually pad the data with an equal amount of zeros
                    % on both sides of it. Note that Matlab's included
                    % implementation of padding simply trails zeros at the
                    % end of the data instead of symmetrically placing
                    % them on both sides.
                    PadData = [zeros(ZeroPad,1); WinDat; zeros(ZeroPad,1)];
    
                    % Compute the Fast Fourier Transform of the solution
                    % norms.
                    DataFFT = fft(PadData);
    
                    % Calculate the two-sided power spectrum.
                    PowSpec2 = (abs(DataFFT).^2)/LengthFFT;
    
                    % Due to the symmetry produced by the real-value data,
                    % obtain the single-sided power spectrum using the
                    % first half of the total spectrum values.
                    PowSpec1 = PowSpec2(1:(HalfFFT+1));
                    PowSpec1(2:(end-1)) = 2*PowSpec1(2:(end-1));
    
                    % % Plot the one-sided power spectrum against the
                    % % periods.
                    % figure
                    % plot(1./FreqDom,PowSpec1)
    
                    % % Find the indices of the maximum power frequency.
                    % [~,FreqInd] = findpeaks(PowSpec1);
                    
                    % Find the index of the maximum power frequency.
                    [~,FreqInd] = max(PowSpec1);
    
                    % Produce potential oscillation periods from the
                    % frequencies.
                    OscPerEsts = 1./FreqDom;
    
                    % Estimate the oscillation period.
                    PeriodFFT = OscPerEsts(FreqInd);

                % Otherwise Fast Fourier Transform is not employed.
                else

                    % Return an empty object.
                    PeriodFFT = [];

                end

                % Proceed if a distances betweeen peaks estimate was
                % flagged.
                if Methods(1) == 1

                    % For the vector indices of norm data with the mean
                    % removed, find peaks that lie within a chosen
                    % percentage of the maximum peak height.
                    [~,locPks] = findpeaks(data,'MinPeakHeight', ...
                        max(data)*peakFactor);
    
                    % Find the mean of the differences between the times at
                    % which the norm peaks occur; this provides an
                    % additional estimate for the period using distances
                    % between maxima.
                    PeriodPks = mean(diff(LatTime(locPks)));

                % Otherwise distances betweeen peaks is not employed.
                else

                    % Return an empty object.
                    PeriodPks = [];

                end

                % Record the period estimates.
                periods.AC = PeriodAC;
                periods.FFT = PeriodFFT;
                periods.Peaks = PeriodPks;
    
                % Record the state variable maxima.
                periods.maxima = max(LatSols);
    
                % Record the state variable minima.
                periods.minima = min(LatSols);
    
                % Record nans for the equilibrium.
                periods.equilibrium = nan(size(LatSols(1,:)));
    
                % Record an informational message.
                periods.message = 'Period successfully estimated.';

            % Otherwise not enough peaks exist to estimate an oscillation
            % period and the system is assumed to be near equilibrium.
            else

                % Proceed if an autocorrelation estimate was flagged.
                if Methods(3) == 1

                    % Record a zero period for the estimation method.
                    periods.AC = 0;

                % Otherwise autocorrelation is not employed.
                else

                    % Return an empty object.
                    periods.AC = [];

                end

                % Proceed if a Fast Fourier Transform estimate was
                % flagged.
                if Methods(2) == 1

                    % Record a zero period for the estimation method.
                    periods.FFT = 0;

                % Otherwise Fast Fourier Transform is not employed.
                else

                    % Return an empty object.
                    periods.FFT = [];

                end

                % Proceed if a distances betweeen peaks estimate was
                % flagged.
                if Methods(1) == 1

                    % Record a zero period for the estimation method.
                    periods.Peaks = 0;

                % Otherwise distances betweeen peaks is not employed.
                else

                    % Return an empty object.
                    periods.Peaks = [];

                end

                % Record the state variable maxima.
                periods.maxima = max(LatSols);

                % Record the state variable minima.
                periods.minima = min(LatSols);

                % Record the final latter-trajectory values for the
                % fixed point.
                periods.equilibrium = LatSols(end,:);
        
                % Record an informational message.
                periods.message = 'Minimum number of peaks not met.';

            end

        end

    % Otherwise the difference between extreme norm values is smaller than
    % the chosen thershold value and the system is assumed to be near
    % equilibria.
    else

        % Proceed if an autocorrelation estimate was flagged.
        if Methods(3) == 1

            % Record a zero period for the estimation method.
            periods.AC = 0;

        % Otherwise autocorrelation is not employed.
        else

            % Return an empty object.
            periods.AC = [];

        end

        % Proceed if a Fast Fourier Transform estimate was
        % flagged.
        if Methods(2) == 1

            % Record a zero period for the estimation method.
            periods.FFT = 0;

        % Otherwise Fast Fourier Transform is not employed.
        else

            % Return an empty object.
            periods.FFT = [];

        end

        % Proceed if a distances betweeen peaks estimate was
        % flagged.
        if Methods(1) == 1

            % Record a zero period for the estimation method.
            periods.Peaks = 0;

        % Otherwise distances betweeen peaks is not employed.
        else

            % Return an empty object.
            periods.Peaks = [];

        end

        % Record the state variable maxima.
        periods.maxima = max(solutions);

        % Record the state variable minima.
        periods.minima = min(solutions);

        % Record the final numerical solution values for the equilibrium.
        periods.equilibrium = solutions(end,:);

        % Record an informational message.
        periods.message = 'Minimum amplitude tolerance not met.';

    end

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that estimates an orbit period with nonuniformly sampled data.
function periods = TrajectoryPeriod(fun,times,solutions,tPercent,numPeaks,ampTolerance,peakFactor,odeIntStr,Methods,options,FlagFP,Threshold,contInt)

    % Calculate the number of time and solution points.
    NumTime = length(times);
    NumSol = length(solutions);

    % Create a cell array that contains all ode solvers that are part of
    % Matlab as of February 2025.
    odesML = {'ode45' 'ode23' 'ode78' 'ode89' 'ode113' 'ode15s' ...
        'ode23s' 'ode23t' 'ode23tb' 'ode15i'};

    % % % % Check whether the function arguments have the correct classes.
    % The ODE system.
    if ~isa(fun,'function_handle')

        % Display an error message and terminate the function.
        error('The ODE system must be a function handle.')

    end

    % The observation times.
    if ~isnumeric(times) || (sum(size(times) == 1) ~= 1)

        % Display an error message and terminate the function.
        error('The observation times must be a numeric vector.')

    end

    % The solution data.
    if ~isnumeric(solutions) || (NumSol ~= NumTime)

        % Display an error message and terminate the function.
        error('The solution observations must be a numeric array with the same length as the time vector.')

    end

    % If an empty vector was provided for the fourth input argument, or it
    % was omitted, set a default value.
    if (nargin < 4) || isempty(tPercent)

        % Utilize the entire signal.
        tPercent = 1;

    % Otherwise check whether the latter percentage of solution data to
    % consider is an element of the interval (0,1].
    elseif (nargin < 5) && ((tPercent <= 0) || (tPercent > 1))

        % Display an error message and terminate the function.
        error('The latter percentage of data to be considered must belong to the interval (0,1].')

    end

    % If an empty vector was provided for the fifth input argument, or it
    % was omitted, set a default value.
    if (nargin < 5) || isempty(numPeaks)

        % Require at least three peaks.
        numPeaks = 3;

    % Check whether the number of normalized oscillation peaks required is
    % an integer greater than 1.
    elseif (nargin < 6) && (mod(numPeaks,1) ~= 0) && (numPeaks < 2)

        % Display an error message and terminate the function.
        error('The minimum number of normalized oscillation peaks needed to estimate the period must be an integer greater than 1.')

    end

    % If an empty vector was provided for the sixth input argument, or it
    % was omitted, set a default value.
    if (nargin < 6) || isempty(ampTolerance)

        % Only consider normalized oscillations with an amplitudes greater
        % than or equal to 1e-7.
        ampTolerance = 1e-7;

    % Check whether the minimum normalized oscillation amplitude to be
    % considered is positive.
    elseif (nargin < 7) && (ampTolerance <= 0)

        % Display an error message and terminate the function.
        error('The minimum acceptable amplitude size in considering oscillations must be positive.')

    end

    % If an empty vector was provided for the fourth input argument, or it
    % was omitted, set a default value.
    if (nargin < 7) || isempty(peakFactor)

        % Utilize the entire signal.
        peakFactor = 0.85;

    % Otherwise check whether the latter percentage of solution data to
    % consider is an element of the interval (0,1].
    elseif (nargin < 8) && ((peakFactor <= 0) || (peakFactor > 1))

        % Display an error message and terminate the function.
        error('The scaling factor that determines which peaks to consider must belong to the interval (0,1].')

    end

    % If an empty vector was provided for the seventh input argument, or it
    % was omitted, set a default value.
    if (nargin < 8) || isempty(odeIntStr)

        % Default to using the ode45 numerical integrator.
        odeIntStr = 'ode45';

    % Check whether the chosen numerical ODE integrator is one included in
    % Matlab.
    elseif (nargin < 9) && ~ismember(odeIntStr,odesML)

        % Display an error message and terminate the function.
        error('The numerical ODE integrator must be one included in Matlab.')

    end

    % If an empty vector was provided for the seventh input argument, or it
    % was omitted, set a default value.
    if (nargin < 9) || isempty(Methods)

        % Default to using using only the distances between peaks.
        Methods = [1 0 0];

    % Check whether the period estimation method flags are coded as ones or
    % zeros.
    elseif (nargin < 10) && (sum(ismember(Methods,[0 1])) ~= 3)

        % Display an error message and terminate the function.
        error('The entries of the period estimation methods vector must contain only zeros or ones.')

    end

    % If an empty vector was provided for the eighth input argument, or it
    % was omitted, set a default value.
    if (nargin < 10) || isempty(options)

        % Set the default ODE solver options.
        options = odeset('RelTol',1e-3,'AbsTol',1e-6);

    end

    % If an empty vector was provided for the sixth input argument, or it
    % was omitted, set a default value.
    if (nargin < 11) || isempty(FlagFP)

        % Do not set a fixed point detection event function.
        FlagFP = 0;

    % Otherwise check whether the fixed point detection flag is either 0 or
    % 1.
    elseif (nargin < 12) && (FlagFP ~= 0) && (FlagFP ~= 1)

        % Display an error message and terminate the function.
        error('The fixed point detection event function must be flagged with either 0 or 1.')

    end

    % If an empty vector was provided for the seventh input argument, or it
    % was omitted, and fixed point detection was opted for, set a default
    % value.
    if ((nargin < 12) || isempty(FlagFP)) && (FlagFP == 1)

        % Set a default threshold value.
        Threshold = min([options.AbsTol options.RelTol]);

    % Otherwise, if an empty vector was provided for the seventh input
    % argument, or it was omitted, and fixed point detection was not opted
    % for, set a default value.
    elseif ((nargin < 12) || isempty(FlagFP)) && (FlagFP == 0)

        % Set the default threshold value.
        Threshold = [];

    % Otherwise check whether the fixed point detection threshold is a
    % number greater than 0.
    elseif (nargin < 13) && (Threshold <= 0)

        % Display an error message and terminate the function.
        error('The fixed point detection threshold must be a positive number.')

    end

    % If an empty vector was provided for the ninth input argument, or it
    % was omitted, set a default value.
    if (nargin < 13) || isempty(contInt)

        % Do not continue integration.
        contInt = 0;

    % Check whether the number of numerical integration continuations is a
    % nonnegative integer.
    elseif (nargin < 14) && (mod(contInt,1) ~= 0) && (contInt >= 0)

        % Display an error message and terminate the function.
        error('The number of additional integrations must be a nonnegative integer.')

    end

    % The latter percentage of solution data to consider.
    if (nargin < 5) && ~isempty(tPercent) && (~isnumeric(tPercent) || (length(tPercent) > 1))

        % Display an error message and terminate the function.
        error('The latter percentage of data to be considered must be a numeric scalar.')

    end

    % The number of normalized oscillation peaks required.
    if (nargin < 6) && ~isempty(numPeaks) && (~isnumeric(numPeaks) || (length(numPeaks) > 1))

        % Display an error message and terminate the function.
        error('The minimum number of normalized oscillation peaks needed must be a numeric scalar.')

    end

    % The minimum normalized oscillation amplitude to be considered.
    if (nargin < 7) && ~isempty(ampTolerance) && (~isnumeric(ampTolerance) || (length(ampTolerance) > 1))

        % Display an error message and terminate the function.
        error('The minimum acceptable amplitude size must be a numeric scalar.')

    end

    % The latter percentage of solution data to consider.
    if (nargin < 8) && ~isempty(peakFactor) && (~isnumeric(peakFactor) || (length(peakFactor) > 1))

        % Display an error message and terminate the function.
        error('The scaling factor that determines which peaks to consider must be a numeric scalar.')

    end

    % The chosen numerical ODE integrator.
    if (nargin < 9) && (~ischar(odeIntStr) || ~isstring(odeIntStr))

        % Display an error message and terminate the function.
        error('The numerical ODE integrator function handle must be specified by name as a character or string vector.')

    end

    % Check whether the ninth input argument is a numerical vector of
    % three elements.
    if (nargin < 10) && ~isempty(Methods) && (~isnumeric(Methods) || (length(Methods) ~= 3))

        % If not, display an error message and terminate the function.
        error('The period estimation method flags vector must be a numeric vector with three entries.')

    end

    % Check whether the tenth input argument is an object.
    if (nargin < 11) && ~isstruct(options)

        % If not, display an error message and terminate the function.
        error('The numerical ODE integrator options must be a structure for numerical ODE solvers.')

    end

    % Check whether the eleventh input argument is a numeric scalar.
    if (nargin < 12) && ~isempty(FlagFP) && (~isnumeric(FlagFP) || (length(FlagFP) > 1))

        % If not, display an error message and terminate the function.
        error('The fixed point detection flag must be a numeric scalar.')

    end

    % Check whether the twelfth input argument is a numeric scalar.
    if (nargin < 13) && ~isempty(Threshold) && (~isnumeric(Threshold) || (length(Threshold) > 1))

        % If not, display an error message and terminate the function.
        error('The fixed point detection threshold msut be a numeric scalar.')

    end

    % Check whether the thirteenth input argument is a numeric scalar.
    if (nargin < 14) && ~isempty(contInt) && (~isnumeric(contInt) || (length(contInt) > 1))

        % If not, display an error message and terminate the function.
        error('The maximum number of integration continuations must be a numeric scalar.')

    end

    % Check whether the solution matrix has the correct dimensions.
    if  size(solutions,1) ~= NumTime

        % Transpose the solution matrix so that the columns correspond to
        % the state variables.
        solutions = solutions';

    end

    % Create an empty output object.
    periods = [];

    % % Store the outcome of searching for a fixed point event flag within
    % % the subsequent data.
    % fpfl = sum(~isnan(out(:,8-4)));

    % Find the index of the start of the specified latter percent of the
    % data.
    LatInd = round((1-tPercent)*NumTime)+1;

    % Create vectors that hold the latter percent of data times and values.
    LatTime = times(LatInd:end);
    LatSols = solutions(LatInd:end,:);

    % Compute the norms of the latter solution points.
    LatNorm = arrayfun(@(idx) norm(solutions(idx,:)),(LatInd:NumTime).');

    % Find the minimum and maximum values of the norms.
    MinLatNorm = min(LatNorm);
    MaxLatNorm = max(LatNorm);

    % Store the value of the difference between the minimum and maximum
    % norm values.
    HeightLatNorm = MaxLatNorm-MinLatNorm;

    % If the difference between extreme norm values is larger than a
    % thershold, or additional integration is called for, then estimate the
    % oscillation periods.
    if (HeightLatNorm >= ampTolerance) || (contInt > 0)

        % Store the initial integration final time.
        tFinal = times(end);

        % Check whether additional integration is required.
        if contInt > 0

            % Define a flag that when 0 indicates no period has been
            % estimated, while when 1 indicates otherwise.
            perFound = 0;
    
            % Find the difference between the last and first initial
            % integration times.
            tSpan = round(tFinal - times(1));
    
            % Copy the final integration time.
            NextTimes = tFinal;

            % Copy the difference between the minimum and maximum norm
            % values.
            DifExtNorm = HeightLatNorm;

            % Identify any norm peaks that are within a chosen fraction of
            % the maximum value.
            MaxPks = findpeaks(LatNorm,'MinPeakHeight', ...
                MaxLatNorm*peakFactor);
    
            % Loop through the maximum number of extra intigrations plus
            % one; the extra count is necessary as conditions for
            % estimating an oscillation period are checked before
            % integration continuation begins.
            for i = 1:(contInt+1)

                % Check whether the difference between the maximum and
                % minimum norm values is greater than the chosen amplitude
                % size threshold, and at least as many peaks exist as the
                % prescribed number; if met, proceed to estimate the
                % oscillation period.
                if (DifExtNorm >= ampTolerance) && (length(MaxPks) >= numPeaks)

                    % Find the number of latter times.
                    NumLatTime = length(LatTime);

                    % % Remove the mean from the solution norms data in order
                    % % to show the oscillations more clearly.
                    % data = LatNorm-mean(LatNorm);

                    % Proceed if a Lomb-Scargle power spectrum estimate was
                    % flagged.
                    if Methods(3) == 1

                        % Calculate the Lomb-Scargle power spectrum of the
                        % orbit signal and the frequencies at which it is
                        % evaluated.
                        [PowSpecPlom,FreqPlom] = plomb(LatNorm,LatTime, ...
                            'power');
    
                        % Find the index of the maximum power spectrum
                        % value.
                        [~,LocPlom] = max(PowSpecPlom);
    
                        % Compute the reciprocal of the frequency
                        % associated with the largest power spectrum peak.
                        PeriodPlom = 1/FreqPlom(LocPlom);

                    % Otherwise Lomb-Scargle power spectrum is not
                    % employed.
                    else

                        % Return an empty object.
                        PeriodPlom = [];

                    end

                    % Proceed if a Nonuniform Fast Fourier Transform
                    % estimate was flagged.
                    if Methods(2) == 1

                        % Create the frequency vector of the norms data.
                        FreqDom = (0:(NumLatTime-1))/NumLatTime;
    
                        % Compute the Nonuniform Fast Fourier Transform of
                        % the solution norms.
                        DataNUFFT = nufft(LatNorm,LatTime);
    
                        % Calculate the associated power spectrum.
                        PowSpec = (abs(DataNUFFT).^2)/NumLatTime;
                        
                        % Find the index of the maximum power frequency.
                        [~,FreqInd] = ...
                            findpeaks(PowSpec,'SortStr','descend');
    
                        % Produce potential oscillation periods from the
                        % frequencies.
                        OscPerEsts = 1./FreqDom;
    
                        % Estimate the oscillation period.
                        PeriodNUFFT = OscPerEsts(FreqInd(1));

                    % Otherwise Nonuniform Fast Fourier Transform is not 
                    % employed.
                    else

                        % Return an empty object.
                        PeriodNUFFT = [];

                    end

                    % Proceed if a distances betweeen peaks estimate was
                    % flagged.
                    if Methods(1) == 1

                        % For the vector indices of norm data with the mean
                        % removed, find peaks that lie within a chosen
                        % percentage of the maximum peak height.
                        [~,locPks] = findpeaks(LatNorm,'MinPeakHeight', ...
                            max(LatNorm)*peakFactor);
    
                        % Find the mean of the differences between the
                        % times at which the norm peaks occur; this
                        % provides an additional estimate for the period
                        % using distances between maxima.
                        PeriodPks = mean(diff(LatTime(locPks)));

                    % Otherwise distances betweeen peaks is not employed.
                    else

                        % Return an empty object.
                        PeriodPks = [];

                    end

                    % Record the period estimates.
                    periods.Plomb = PeriodPlom;
                    periods.NUFFT = PeriodNUFFT;
                    periods.Peaks = PeriodPks;
    
                    % Record the state variable maxima.
                    periods.maxima = max(LatSols);
    
                    % Record the state variable minima.
                    periods.minima = min(LatSols);
    
                    % Record NaNs for the equilibrium.
                    periods.equilibrium = nan(size(LatSols(1,:)));
    
                    % Record an informational message.
                    periods.message = ['Period successfully estimated after ' num2str(i-1) ' continuations.'];

                    % Set the period estimation success flag to 1.
                    perFound = 1;

                    % Break the loop when the conditions are met.
                    break

                end

                % Check whether the loop surpassed the number of
                % continuations specified.
                if i > contInt

                    % Break the loop when the conditions are met.
                    break

                end
    
                % Find the subsequent interval of integration.
                NextTimes = [NextTimes(end) (NextTimes(end)+tSpan)];
    
                % Extend the orbit in forward time.
                NextSols = GenerateTrajectories(fun,solutions(end,:), ...
                    NextTimes,odeIntStr,options);

                % Compute the norms of the subsequent solution points.
                NextNorms = arrayfun(@(idx) norm(NextSols.XY(idx,:)), ...
                    (1:length(NextSols.t)).');
    
                % Concatenate the unique integration times, orbit values,
                % and the norms of the solution points.
                LatTime = [LatTime; NextSols.t(2:end)];
                LatSols = [LatSols; NextSols.XY(2:end,:)];
                LatNorm = [LatNorm; NextNorms(2:end)];
    
                % Find the minimum and maximum values of the norms.
                MinNorm = min(LatNorm);
                MaxNorm = max(LatNorm);

                % Calculate the difference between norm extreme values.
                DifExtNorm = MaxNorm-MinNorm;

                % Identify any norm peaks that are within a chosen fraction
                % of the maximum value.
                MaxPks = findpeaks(LatNorm,'MinPeakHeight', ...
                    MaxNorm*peakFactor);

            end

            % If no period was found, then there are no oscillations
            % detected and the system is assumed to be near equilibrium.
            if perFound == 0

                % Check whether both the minimum amplitude and number of
                % peaks requirements were not met.
                if (DifExtNorm < ampTolerance) && (length(MaxPks) < numPeaks)
    
                    % Proceed if a Lomb-Scargle power spectrum estimate was
                    % flagged.
                    if Methods(3) == 1

                        % Record a zero period for the estimation method.
                        periods.Plomb = 0;

                    % Otherwise Lomb-Scargle power spectrum is not
                    % employed.
                    else

                        % Return an empty object.
                        periods.Plomb = [];

                    end
    
                    % Proceed if an Noninform Fast Fourier Transform
                    % estimate was
                    % flagged.
                    if Methods(2) == 1

                        % Record a zero period for the estimation method.
                        periods.NUFFT = 0;

                    % Otherwise Noninform Fast Fourier Transform is not
                    % employed.
                    else

                        % Return an empty object.
                        periods.NUFFT = [];

                    end

                    % Proceed if a distances betweeen peaks estimate was
                    % flagged.
                    if Methods(1) == 1

                        % Record a zero period for the estimation method.
                        periods.Peaks = 0;

                    % Otherwise distances betweeen peaks is not employed.
                    else

                        % Return an empty object.
                        periods.Peaks = [];

                    end
        
                    % Record the state variable maxima.
                    periods.maxima = max(LatSols);
        
                    % Record the state variable minima.
                    periods.minima = min(LatSols);
        
                    % Record the final latter-trajectory values for the
                    % fixed point.
                    periods.equilibrium = LatSols(end,:);
        
                    % Record an informational message.
                    periods.message = 'Minimum amplitude tolerance and number of peaks not met.';

                % Check whether only the minimum amplitude requirement was
                % not met.
                elseif DifExtNorm < ampTolerance

                    % Proceed if a Lomb-Scargle power spectrum estimate was
                    % flagged.
                    if Methods(3) == 1

                        % Record a zero period for the estimation method.
                        periods.Plomb = 0;

                    % Otherwise Lomb-Scargle power spectrum is not
                    % employed.
                    else

                        % Return an empty object.
                        periods.Plomb = [];

                    end
    
                    % Proceed if an Noninform Fast Fourier Transform
                    % estimate was flagged.
                    if Methods(2) == 1

                        % Record a zero period for the estimation method.
                        periods.NUFFT = 0;

                    % Otherwise Noninform Fast Fourier Transform is not
                    % employed.
                    else

                        % Return an empty object.
                        periods.NUFFT = [];

                    end

                    % Proceed if a distances betweeen peaks estimate was
                    % flagged.
                    if Methods(1) == 1

                        % Record a zero period for the estimation method.
                        periods.Peaks = 0;

                    % Otherwise distances betweeen peaks is not employed.
                    else

                        % Return an empty object.
                        periods.Peaks = [];

                    end
        
                    % Record the state variable maxima.
                    periods.maxima = max(LatSols);
        
                    % Record the state variable minima.
                    periods.minima = min(LatSols);
        
                    % Record the final latter-trajectory values for the
                    % fixed point.
                    periods.equilibrium = LatSols(end,:);
        
                    % Record an informational message.
                    periods.message = 'Minimum amplitude tolerance not met.';

                % Otherwise only the minimum number of peaks requirement
                % was not met.
                else

                    % Proceed if a Lomb-Scargle power spectrum estimate was
                    % flagged.
                    if Methods(3) == 1

                        % Record a zero period for the estimation method.
                        periods.Plomb = 0;

                    % Otherwise Lomb-Scargle power spectrum is not
                    % employed.
                    else

                        % Return an empty object.
                        periods.Plomb = [];

                    end
    
                    % Proceed if an Noninform Fast Fourier Transform
                    % estimate was flagged.
                    if Methods(2) == 1

                        % Record a zero period for the estimation method.
                        periods.NUFFT = 0;

                    % Otherwise Noninform Fast Fourier Transform is not
                    % employed.
                    else

                        % Return an empty object.
                        periods.NUFFT = [];

                    end

                    % Proceed if a distances betweeen peaks estimate was
                    % flagged.
                    if Methods(1) == 1

                        % Record a zero period for the estimation method.
                        periods.Peaks = 0;

                    % Otherwise distances betweeen peaks is not employed.
                    else

                        % Return an empty object.
                        periods.Peaks = [];

                    end
        
                    % Record the state variable maxima.
                    periods.maxima = max(LatSols);
        
                    % Record the state variable minima.
                    periods.minima = min(LatSols);
        
                    % Record the final latter-trajectory values for the
                    % fixed point.
                    periods.equilibrium = LatSols(end,:);
        
                    % Record an informational message.
                    periods.message = 'Minimum number of peaks not met.';

                end
    
            end

        % Otherwise, no integration continuations are demanded so continue
        % to estimating the oscillation period.
        else
    
            % Identify any norm peaks that are within a chosen fraction of
            % the maximum value.
            MaxPks = findpeaks(LatNorm,'MinPeakHeight', ...
                MaxLatNorm*peakFactor);
    
            % Check whether the difference between the maximum and minimum
            % norm values is greater than the chosen amplitude size
            % threshold, and at least as many peaks exist as the prescribed
            % number; if met, proceed to estimate the oscillation period.
            if length(MaxPks) >= numPeaks
    
                % Find the number of latter times.
                NumLatTime = length(LatTime);
    
                % % Remove the mean from the solution norms data in order to
                % % show the oscillations more clearly.
                % data = LatNorm-mean(LatNorm);

                % Proceed if a Lomb-Scargle power spectrum estimate was
                % flagged.
                if Methods(3) == 1

                    % Calculate the Lomb-Scargle power spectrum of the
                    % orbit signal and the frequencies at which it is
                    % evaluated.
                    [PowSpecPlom,FreqPlom] = ...
                        plomb(LatNorm,LatTime,'power');
    
                    % Find the index of the maximum power spectrum value.
                    [~,LocPlom] = max(PowSpecPlom);
    
                    % Compute the reciprocal of the frequency associated
                    % with the largest power spectrum peak.
                    PeriodPlom = 1/FreqPlom(LocPlom);

                % Otherwise Lomb-Scargle power spectrum is not
                % employed.
                else

                    % Return an empty object.
                    PeriodPlom = [];

                end

                % Proceed if a Nonuniform Fast Fourier Transform estimate
                % was flagged.
                if Methods(2) == 1

                    % Create the frequency vector of the norms data.
                    FreqDom = (0:(NumLatTime-1))/NumLatTime;
    
                    % Compute the Nonuniform Fast Fourier Transform of the
                    % solution norms.
                    DataNUFFT = nufft(LatNorm,LatTime);
    
                    % Calculate the associated power spectrum.
                    PowSpec = (abs(DataNUFFT).^2)/NumLatTime;
                    
                    % Find the index of the maximum power frequency.
                    [~,FreqInd] = findpeaks(PowSpec,'SortStr','descend');
    
                    % Produce potential oscillation periods from the
                    % frequencies.
                    OscPerEsts = 1./FreqDom;
    
                    % Estimate the oscillation period.
                    PeriodNUFFT = OscPerEsts(FreqInd(1));

                % Otherwise Nonuniform Fast Fourier Transform is not 
                % employed.
                else

                    % Return an empty object.
                    PeriodNUFFT = [];

                end

                % Proceed if a distances betweeen peaks estimate was
                % flagged.
                if Methods(1) == 1
    
                    % For the vector indices of norm data with the mean
                    % removed, find peaks that lie within a chosen
                    % percentage of the maximum peak height.
                    [~,locPks] = findpeaks(LatNorm,'MinPeakHeight', ...
                        max(LatNorm)*peakFactor);
    
                    % Find the mean of the differences between the times at
                    % which the norm peaks occur; this provides an
                    % additional estimate for the period using distances
                    % between maxima.
                    PeriodPks = mean(diff(LatTime(locPks)));

                % Otherwise distances betweeen peaks is not employed.
                else

                    % Return an empty object.
                    PeriodPks = [];

                end

                % Record the period estimates.
                periods.Plomb = PeriodPlom;
                periods.NUFFT = PeriodNUFFT;
                periods.Peaks = PeriodPks;
    
                % Record the state variable maxima.
                periods.maxima = max(LatSols);
    
                % Record the state variable minima.
                periods.minima = min(LatSols);
    
                % Record NaNs for the equilibrium.
                periods.equilibrium = nan(size(LatSols(1,:)));
    
                % Record an informational message.
                periods.message = 'Period successfully estimated.';

            % Otherwise not enough peaks exist to estimate an oscillation
            % period and the system is assumed to be near equilibrium.
            else

                % Proceed if a Lomb-Scargle power spectrum estimate was
                % flagged.
                if Methods(3) == 1
    
                    % Record a zero period for the estimation method.
                    periods.Plomb = 0;
    
                % Otherwise Lomb-Scargle power spectrum is not
                % employed.
                else
    
                    % Return an empty object.
                    periods.Plomb = [];
    
                end
    
                % Proceed if an Noninform Fast Fourier Transform
                % estimate was flagged.
                if Methods(2) == 1
    
                    % Record a zero period for the estimation method.
                    periods.NUFFT = 0;
    
                % Otherwise Noninform Fast Fourier Transform is not
                % employed.
                else
    
                    % Return an empty object.
                    periods.NUFFT = [];
    
                end
    
                % Proceed if a distances betweeen peaks estimate was
                % flagged.
                if Methods(1) == 1
    
                    % Record a zero period for the estimation method.
                    periods.Peaks = 0;
    
                % Otherwise distances betweeen peaks is not employed.
                else
    
                    % Return an empty object.
                    periods.Peaks = [];
    
                end

                % Record the state variable maxima.
                periods.maxima = max(LatSols);

                % Record the state variable minima.
                periods.minima = min(LatSols);

                % Record the final latter-trajectory values for the
                % fixed point.
                periods.equilibrium = LatSols(end,:);
        
                % Record an informational message.
                periods.message = 'Minimum number of peaks not met.';

            end

        end

    % Otherwise the difference between extreme norm values is smaller than
    % the chosen thershold value and the system is assumed to be near
    % equilibria.
    else

        % Proceed if a Lomb-Scargle power spectrum estimate was flagged.
        if Methods(3) == 1

            % Record a zero period for the estimation method.
            periods.Plomb = 0;

        % Otherwise Lomb-Scargle power spectrum is not
        % employed.
        else

            % Return an empty object.
            periods.Plomb = [];

        end

        % Proceed if an Noninform Fast Fourier Transform
        % estimate was
        % flagged.
        if Methods(2) == 1

            % Record a zero period for the estimation method.
            periods.NUFFT = 0;

        % Otherwise Noninform Fast Fourier Transform is not
        % employed.
        else

            % Return an empty object.
            periods.NUFFT = [];

        end

        % Proceed if a distances betweeen peaks estimate was
        % flagged.
        if Methods(1) == 1

            % Record a zero period for the estimation method.
            periods.Peaks = 0;

        % Otherwise distances betweeen peaks is not employed.
        else

            % Return an empty object.
            periods.Peaks = [];

        end

        % Record the state variable maxima.
        periods.maxima = max(solutions);

        % Record the state variable minima.
        periods.minima = min(solutions);

        % Record the final latter-trajectory values for the fixed point.
        periods.equilibrium = solutions(end,:);

        % Record an informational message.
        periods.message = 'Minimum amplitude tolerance not met.';

    end

end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% A function that finds jumps in orders of magnitude.
function [jumps,orders] = DataJumps(Data,Blocks,Methods,Thresholds)

    % Store the length and size of the data matrix.
    DataSize = size(Data);
    DataLength = length(Data);

    % If an empty vector was provided for the second input argument, or it
    % was omitted, set a default value.
    if (nargin < 2) || isempty(Blocks)

        % Set a single block that is the entire data matrix.
        Blocks = DataLength;

    % Check whether the provided block sizes sum to the length of the data
    % matrix.
    elseif (nargin < 3) && (sum(Blocks) ~= DataLength)

        % Display an error message and terminate the function.
        error('The block sizes must sum to the length of the data matrix.')

    end

    % If an empty vector was provided for the third input argument, or it
    % was omitted, set a default value.
    if (nargin < 3) || isempty(Methods)

        % Default to finding jumps in the data istelf.
        Methods = [1 0];

    % Check whether the period estimation method flags are coded as ones or
    % zeros.
    elseif (nargin < 4) && (sum(ismember(Methods,[0 1])) ~= 2)

        % Display an error message and terminate the function.
        error('The entries of the period estimation methods vector must contain only zeros or ones.')

    end

    % If an empty vector was provided for the fourth input argument, or it
    % was omitted, set a default value.
    if (nargin < 4) || isempty(Thresholds)

        % Set default threshold values.
        Thresholds = [0 0];

    % Otherwise check whether the jump detection thresholds are nonnegative
    % numbers.
    elseif (nargin < 5) && sum((Thresholds < 0)) > 0

        % Display an error message and terminate the function.
        error('Each fixed point detection threshold must be a nonnegative number.')

    end

    % Check whether the data matrix has the correct dimensions.
    if  DataSize(1) ~= sum(Blocks)

        % Transpose the data matrix so that the block sizes correspond to
        % the rows.
        Data = Data';

    end

    % Create empty output objects.
    jumps = [];
    jumpsDa = [];
    jumpsOr = [];
    orders = [];

    % Store the length of othe block sizes vector.
    BlocksLength = length(Blocks);

    % Proceed if jumps in the data orders of magnitude was flagged.
    if Methods(2) == 1

        % Calculate the orders of magniutde of the data matrix entries.
        orders = arrayfun(@(x) floor(log(abs(x)+1e-9)/log(10)),Data);

    end

    % Proceed if the data matrix is not a vector.
    if ~isvector(Data)

        % Proceed if a vector of block lenghts was provided that has more
        % than one element and search each block's column for the first
        % jump.
        if BlocksLength > 1

            % Set the first block's data matrix starting row index.
            BlockStart = 1;

            % Loop through the blocks.
            for i = 1:numel(Blocks)

                % Compute one more than the ith block's data matrix ending
                % row index.
                BlockEndPlusOne = Blocks(i)+BlockStart;

                % Proceed if jumps in the data itself was flagged.
                if Methods(1) == 1

                    % Subset the data matrix to produce the ith block.
                    block = Data(BlockStart:(BlockEndPlusOne-1),:);

                    % Calculate the differences between consecutive column
                    % entries and find the indices where nonzero entries
                    % occur.
                    [iRowDa,iColDa] = find(abs(diff(block)) > Thresholds(1));

                    % Check whether there were any order of mangitude
                    % changes in the ith block.
                    if ~isempty(iRowDa)
    
                        % Take only the unique matrix entry indices.
                        [~,index,~] = unique(iColDa);
    
                        % Store the row and column indices of the first
                        % jumps in each column of the ith block.
                        indices = [iRowDa(index)+BlockStart iColDa(index)];
    
                        % Record the findings along with a label for the
                        % ith block.
                        jumpsDa = [jumpsDa; [ones(size(indices,1),1)*i ...
                            jumpsDa]];
    
                    % Otherwise, no order of mangitude changes exist in the
                    % ith block.
                    else
    
                        % Record an NaN for each column in the ith block
                        % along with a label for the ith block.
                        jumpsDa = [jumpsDa; ...
                            [ones(DataSize(2),1)*i nan(DataSize(2),2)]];
    
                    end

                end

                % Proceed if jumps in orders of magnitude was flagged.
                if Methods(2) == 1

                    % Subset the data matrix to produce the ith block.
                    block = orders(BlockStart:(BlockEndPlusOne-1),:);

                    % Calculate the differences between consecutive column
                    % entries and find the indices where nonzero entries
                    % occur.
                    [iRowOr,iColOr] = find(abs(diff(block)) > Thresholds(2));

                    % Check whether there were any order of mangitude
                    % changes in the ith block.
                    if ~isempty(iRowOr)
    
                        % Take only the unique matrix entry indices.
                        [~,index,~] = unique(iColOr);
    
                        % Store the row and column indices of the first
                        % jumps in each column of the ith block.
                        indices = [iRowOr(index)+BlockStart iColOr(index)];
    
                        % Record the findings along with a label for the
                        % ith block.
                        jumpsOr = [jumpsOr; [ones(size(indices,1),1)*i ...
                            indices]];
    
                    % Otherwise, no order of mangitude changes exist in the
                    % ith block.
                    else
    
                        % Record an NaN for each column in the ith block
                        % along with a label for the ith block.
                        jumpsOr = [jumpsOr; ...
                            [ones(DataSize(2),1)*i nan(DataSize(2),2)]];
    
                    end

                end

                % Set the next block's data matrix starting row index.
                BlockStart = BlockEndPlusOne;

            end

        % Otherwise each column of the entire data matrix is searched for
        % any jumps.
        else

            % Proceed if jumps in the data itself was flagged.
            if Methods(1) == 1

                % Calculate the differences between consecutive column
                % entries and find the indices where nonzero entries occur.
                [iRowDa,iColDa] = find(abs(diff(Data)) > Thresholds(1));
    
                % Check whether there were any order of mangitude changes
                % in the data matrix.
                if ~isempty(iRowDa)
    
                    % Record the row and column indices of the order of
                    % magnitude jumps.
                    jumpsDa = [jumpsDa; [iRowDa+1 iColDa]];
    
                    % Sort the jump indices by rows.
                    jumpsDa = sortrows(jumpsDa);
    
                % Otherwise, no order of mangitude changes exist in the
                % data matrix.
                else
    
                    % Record a pair of NaN indices in the absence of order
                    % of mangitude jumps.
                    jumpsDa = nan(DataSize(2),2);
    
                end

            end

            % Proceed if jumps in orders of magnitude was flagged.
            if Methods(2) == 1

                % Calculate the differences between consecutive column
                % entries and find the indices where nonzero entries occur.
                [iRowOr,iColOr] = find(abs(diff(orders)) > Thresholds(2));
    
                % Check whether there were any order of mangitude changes
                % in the data matrix.
                if ~isempty(iRowOr)
    
                    % Record the row and column indices of the order of
                    % magnitude jumps.
                    jumpsOr = [jumpsOr; [iRowOr+1 iColOr]];
    
                    % Sort the jump indices by rows.
                    jumpsOr = sortrows(jumpsOr);
    
                % Otherwise, no order of mangitude changes exist in the
                % data matrix.
                else
    
                    % Record a pair of NaN indices in the absence of order
                    % of mangitude jumps.
                    jumpsOr = nan(DataSize(2),2);
    
                end

            end

        end

    % Otherwise the data matrix is a vector.
    else

        % Proceed if a vector of block lenghts was provided that has more
        % than one element and search each block's rows for the first jump.
        if length(Blocks) > 1

            % Set the first block's data vector starting row index.
            BlockStart = 1;

            % Loop through the blocks.
            for i = 1:numel(Blocks)

                % Compute one more than the ith block's data vector ending
                % row index.
                BlockEndPlusOne = Blocks(i)+BlockStart;

                % Proceed if jumps in the data itself was flagged.
                if Methods(1) == 1

                    % Subset the data vector to produce the ith block.
                    block = Data(BlockStart:(BlockEndPlusOne-1));

                    % Calculate the differences between consecutive entries
                    % and find the indices where nonzero entries occur.
                    iRowDa = find(abs(diff(block)) > Thresholds(1));
    
                    % Check whether there were any order of mangitude
                    % changes in the ith block.
                    if ~isempty(iRowDa)
    
                        % Take only the unique vector entry indices.
                        [~,index,~] = unique(iRowDa);
    
                        % Record the row indices of the first jump in the
                        % ith block along with a label for the ith block.
                        jumpsDa = [jumpsDa; ...
                            [i iRowDa(index(1))+BlockStart]];
    
                    % Otherwise, no order of mangitude changes exist in the
                    % ith block.
                    else
    
                        % Record an NaN for the ith block along with a
                        % label for the ith block.
                        jumpsDa = [jumpsDa; [i nan]];
    
                    end

                end

                % Proceed if jumps in orders of magnitude was flagged.
                if Methods(2) == 1

                    % Subset the data vector to produce the ith block.
                    block = orders(BlockStart:(BlockEndPlusOne-1));

                    % Calculate the differences between consecutive entries
                    % and find the indices where nonzero entries occur.
                    iRowOr = find(abs(diff(block)) > Thresholds(2));
    
                    % Check whether there were any order of mangitude
                    % changes in the ith block.
                    if ~isempty(iRowOr)
    
                        % Take only the unique vector entry indices.
                        [~,index,~] = unique(iRowOr);
    
                        % Record the row indices of the first jump in the
                        % ith block along with a label for the ith block.
                        jumpsOr = [jumpsOr; ...
                            [i iRowOr(index(1))+BlockStart]];
    
                    % Otherwise, no order of mangitude changes exist in the
                    % ith block.
                    else
    
                        % Record an NaN for the ith block along with a
                        % label for the ith block.
                        jumpsOr = [jumpsOr; [i nan]];
    
                    end

                end

                % Set the next block's data vector starting row index.
                BlockStart = BlockEndPlusOne;

            end

        % Otherwise the entire data vector is searched for any jumps.
        else

            % Proceed if jumps in the data itself was flagged.
            if Methods(1) == 1

                % Calculate the differences between consecutive entries
                % and find the indices where nonzero entries occur.
                iRowDa = find(abs(diff(Data)) > Thresholds(1));
    
                % Check whether there were any order of mangitude changes
                % in the data vector.
                if ~isempty(iRowDa)
    
                    % Record the row indices of the order of magnitude
                    % jumps.
                    jumpsDa = iRowDa+1;
    
                % Otherwise, no order of mangitude changes exist in the
                % data vector.
                else
    
                    % Record an NaN in the absence of order of mangitude
                    % jumps.
                    jumpsDa = nan;
    
                end

            end

            % Proceed if jumps in orders of magnitude was flagged.
            if Methods(2) == 1

                % Calculate the differences between consecutive entries
                % and find the indices where nonzero entries occur.
                iRowOr = find(abs(diff(orders)) > Thresholds(2));
    
                % Check whether there were any order of mangitude changes
                % in the data vector.
                if ~isempty(iRowOr)
    
                    % Record the row indices of the order of magnitude
                    % jumps.
                    jumpsOr = iRowOr+1;
    
                % Otherwise, no order of mangitude changes exist in the
                % data vector.
                else
    
                    % Record an NaN in the absence of order of mangitude
                    % jumps.
                    jumpsOr = nan;
    
                end

            end

        end

    end

    % Return the jumps results.
    jumps.Data = jumpsDa;
    jumps.Orders = jumpsOr;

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