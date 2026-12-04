%% Set the working directory to the source file location.
cd 

%% Set the decimal precision displayed.
format longG % short
format compact

%% Clear the workspace.
clear

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Calculation and Plotting of Critical Manifolds for a Dimensionless PN-System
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

% Name the parameters for easier use.
p1=pars(1); p2=pars(2); p3=pars(3); n5=pars(4); r=pars(5);
s=pars(6); q=pars(7);

% --------------------------------------------------------------------------------
% Plot an Example Canard Explosion in the Phase Plane
%% -------------------------------------------------------------------------------
% Set p1 to the desired value.
p1 = 250;

% Store relevant parameters and their names.
u = p1/p2;
v = q/p2;

% Calculate the critical manifold horizontal coordinates.
Pp = (u*(p3-1) + sqrt(u*(u*(1+p3)^2-4*p3)))/(2*u*p3);
Pm = (u*(p3-1) - sqrt(u*(u*(1+p3)^2-4*p3)))/(2*u*p3);
Psn = (sqrt(p3)-sqrt(u))/(p3*sqrt(u));
Nsn = (p3*(u-1)+(sqrt(p3)-sqrt(u))^2)/(v*p3);

% Ensure that only nonnegative values are used.
if Pp < 0 
    Pp = 0;
end
if Pm < 0 
    Pm = 0;
end

% Compute the corresponding manifold branch coordinates.
Psm1 = linspace(Pm,Psn,100);
Nsm1 = ((u-1) + u*(p3-1).*Psm1 - u*p3*Psm1.^2)./(v*(1+p3.*Psm1));
Psm2 = linspace(Psn,Pp,100);
Nsm2 = ((u-1) + u*(p3-1).*Psm2 - u*p3*Psm2.^2)./(v*(1+p3.*Psm2));

% Aggregate the critical manifold branch data.
Psm = [Psm1 Psm2];
Nsm = [Nsm1 Nsm2];

% Set the ODE solver and numerical integrator options.
solver = 'ode89';
optODE = odeset('RelTol',1e-14,'AbsTol',1e-14,'NonNegative',1:2);

% chpval = [250 0.3927293574838 0.100728885773608 0.794067277941035]; % Steady State
% tFin = 1;
% Store the orbit data.
% % Relaxation oscillation
o1 = pn_system_dimensionless([0 1e1], ...
    [5.80739023940032e-6 0.766786680028857], ...
    [250 pars(2:3) 0.38 pars(5:7)], ...
    solver,optODE);
% % Canard with head
o2 = pn_system_dimensionless([0 7], ...
    [0.253039051187453 0.715511586706476], ...
    [250 pars(2:3) 0.3927293574837 pars(5:7)], ...
    solver,optODE);
% % Canard hithout head
o3 = pn_system_dimensionless([0 3.1], ...
    [0.270200892549201 0.698042814618641], ...
    [250 pars(2:3) 0.39272935748376 pars(5:7)], ...
    solver,optODE);

% Define colors for each qualitative outcome.
colsm = 'k';
col1 = [0.6350, 0.0780, 0.1840];
col2 = [0.9290, 0.6940, 0.1250];
col3 = [0, 0.4470, 0.7410];

% Define line styles for each qualitative outcome.
ls1 = '-';
ls2 = '-.';
ls3 = ':';

% Plot multiple dynamics in a single figure.
figure('Position',[6e2 3e2 1200 900])

% Calculate and set the axes limits.
xlimMax = max([Psm max(o1(:,2)) max(o2(:,2)) max(o3(:,2))]);
xlim([0 xlimMax])
xlim([0 1])
ylimMax = max([Nsm max(o1(:,3)) max(o2(:,3)) max(o3(:,3))]);
ylim([0 ylimMax])
ylim([0 0.9])

% 
hold on
xline([0 0],'color',colsm,'LineWidth',4.5,Layer='bottom')
psm1 = plot(Psm1,Nsm1,'--','color',colsm,'LineWidth',4.5, ...
    'DisplayName','Unstable Branch');
psm2 = plot(Psm2,Nsm2,'-','color',colsm,'LineWidth',4.5, ...
    'DisplayName','Stable Branch');
po1 = plot(o1(:,2),o1(:,3),ls1,'color',col1,'LineWidth',4, ...
    'DisplayName','Relaxation Oscillation');
po2 = plot(o2(:,2),o2(:,3),ls2,'color',col2,'LineWidth',4, ...
    'DisplayName','Canard With Head');
po3 = plot(o3(:,2),o3(:,3),ls3,'color',col3,'LineWidth',4, ...
    'DisplayName','Canard Without Head');
hold off
set(gca,'FontSize',32)
xlabel('Pathogen (P)','FontSize',36)
ylabel('Innate immune response (N)','FontSize',36)

% Set the legend.
leg = legend([po3 po2 po1 psm2 psm1],'Location','northeast');

% --------------------------------------------------------------------------------
% Plot Two Examples of Critical Manifold Groups and Their Special Points
%% -------------------------------------------------------------------------------
% Define colors for each axis.
AxisCol = 'k';

% Define line width for each axis.
AxisWdth = 4.5;

% Define colors for each curve.
LinCol = 'k';

% Define line styles for each curve.
LinSty = {'-','--','-.',':'};

% Define line width for each curve.
LinWdth = 4;

% Define the size of each point.
PtsSize = 13^2;

% Define the line width of each point.
PtsWdth = 3;

% Define the line color of each point.
PtsCol = LinCol;

% Define the face color of each point.
PtsFace = 'w';

% Define the parameter v.
v = pars(7)/pars(2);

% Create a matrix whose rows are parameter values to change over a
% loop.
% These are for changing u values.
% Row 1: AB, B, BC cases
% Row 2: C, CD, D cases
Pars = {
        [(5/13)^2; 0.5; 1], ...
        [1.1; 25; 30]
        };

% Store the number of parameter changes.
NumPars = length(Pars);

% Set the number of curve points to compute.
NumPts = 1e3;

% Create a cell array to hold the curve coordinates.
CurveCM = cell(1,NumPars);

% Create a cell array to hold the point coordinates.
PointsCM = CurveCM;

% Create a matrix whose rows correspond the horizontal and vertical
% plot limits.
% These are for two figures.
AxLims = cat(3,repmat([0 1],2,1),[[0 0.4]; [0 20]]);

% Loop through the number of figures, which is equal to the number of
% parameter value changes.
for i = 1:NumPars

    % Store the number of parameter changes for the ith index.
    NumChng = size(Pars{i},1);

    % Construct a curve output matrix for the ith index's results.
    CurveCM{i} = zeros(2,NumPts,NumChng);

    % Construct a points output matrix for the ith index's results. 
    PointsCM{i} = zeros(4,2,NumChng);

    % Create an empty object to hold the relevant plots.
    plots = cell(1,NumChng);

    % Create a new figure.
    figure

    % Enable overlaying plots.
    hold on

    % Plot a vertical line through the origin.
    xline([0 0],LinSty{1},'Color',LinCol,'LineWidth',LinWdth, ...
        Layer='bottom');

    % Loop through the number of parameter changes for the ith index.
    for j = 1:NumChng

        % Store the parameter values that are to vary.
        % These are for changing u values.
        U = Pars{i}(j);
        P3 = pars(3);

        % Calculate the critical manifold endpoint horizontal value
        % coordinates.
        Pm = (U*(P3-1) - sqrt(U*(U*(1+P3)^2-4*P3)))/(2*U*P3);
        Pp = (U*(P3-1) + sqrt(U*(U*(1+P3)^2-4*P3)))/(2*U*P3);

        % Discard the manifold zeros if they are complex numbers.
        % Check the larger root for an imaginary component.
        if ~isreal(Pm)

            % If complex, replace the value with NaN.
            Pm = NaN;

        end
        % Check the smaller root for an imaginary component.
        if ~isreal(Pp)

            % If complex, replace the value with NaN.
            Pp = NaN;

        end

        % Calculate the critical manifold saddle-node coordinates.
        Psn = (sqrt(P3)-sqrt(U))/(P3*sqrt(U));
        Nsn = (P3*(U-1)+(sqrt(P3)-sqrt(U))^2)/(v*P3);

        % Calculate the critical manifold transcritical coordinates.
        Ptc = 0;
        Ntc = (U-1)/v;

        % Store the points data.
        PointsCM{i}(1,:,j) = [Pm 0];
        PointsCM{i}(2,:,j) = [Pp 0];
        PointsCM{i}(3,:,j) = [Psn Nsn];
        PointsCM{i}(4,:,j) = [Ptc Ntc];

        % Ensure that only nonnegative values are used.
        if (Pm < 0) && (Pp < 0)

            % Compute the curve data.
            Pcm = linspace(0,0,NumPts);
            Ncm = ((U-1) + U*(P3-1).*Pcm - U*P3*Pcm.^2)./(v*(1+P3.*Pcm));

        elseif (Pm < 0) && (Pp > 0)

            % Compute the curve data.
            Pcm = linspace(0,Pp,NumPts);
            Ncm = ((U-1) + U*(P3-1).*Pcm - U*P3*Pcm.^2)./(v*(1+P3.*Pcm));

        elseif (Pm >= 0) && (Pp > 0)

            % Compute the curve data.
            Pcm = linspace(Pm,Pp,NumPts);
            Ncm = ((U-1) + U*(P3-1).*Pcm - U*P3*Pcm.^2)./(v*(1+P3.*Pcm));

        elseif (Pm <= 0) && (Pp == 0)

            % Compute the curve data.
            Pcm = 0;
            Ncm = ((U-1) + U*(P3-1).*Pcm - U*P3*Pcm.^2)./(v*(1+P3.*Pcm));

        end

        % Store the curve data.
        CurveCM{i}(1,:,j) = Pcm;
        CurveCM{i}(2,:,j) = Ncm;

        % Plot the curve.
        % These are for changing u values.
        plots{j} = plot(Pcm,Ncm,LinSty{1+j},'Color',LinCol, ...
            'LineWidth',LinWdth,'DisplayName', ...
            ['$u = ' num2str(U) '$']);

        % Proceed if the transcritical and saddle-node bifurcations
        % coincide.
        if sum(diff(PointsCM{i}(3:4,:,j))) == 0

            % Plot the points.
            scatter([Pm Pp],[0 0],PtsSize,PtsCol,"filled","o", ...
                'MarkerFaceColor','k','LineWidth',PtsWdth);
            scatter(Psn,Nsn,PtsSize,PtsCol,"diamond", ...
                'MarkerFaceColor',PtsFace,'LineWidth',PtsWdth);

        % Otherwise the bifurcations are unique points, if they exist.
        else
        
            % Plot the points.
            scatter([Pm Pp],[0 0],PtsSize,PtsCol,"filled","o", ...
                'MarkerFaceColor','k','LineWidth',PtsWdth);
            scatter(Psn,Nsn,PtsSize,PtsCol,"o", ...
                'MarkerFaceColor',PtsFace,'LineWidth',PtsWdth);
            scatter(Ptc,Ntc,PtsSize,PtsCol,"square", ...
                'MarkerFaceColor',PtsFace,'LineWidth',PtsWdth);

        end

    end

    % Turn off overlaying plots.
    hold off

    % Set the figure baseline font size.
    set(gca,'FontSize',32)

    % Set the figure axes.
    xlabel('Pathogen (P)','FontSize',36)
    ylabel('Innate immune response (N)','FontSize',36)

    % Set the legend.
    leg = legend([plots{1:NumChng}],'Location','northeast', ...
        'Interpreter','latex');

    % Set the axes limits.
    xlim(AxLims(i,:,1))
    ylim(AxLims(i,:,2))

end