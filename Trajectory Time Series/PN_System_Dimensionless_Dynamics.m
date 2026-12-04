%% Set the working directory to the source file location.
cd 

%% Set the decimal precision displayed.
format longG % short
format compact

%% Clear the workspace.
clear

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Calculation and Plotting of Dynamics for a Dimensionless PN-System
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
% -----------------------------------------------
% System initial conditions:
% -----------------------------------------------
inits = [0.5 0];

% Name the parameters for easier nondimensionalization.
p1=pars(1); p2=pars(2); p3=pars(3); n5=pars(4); b=pars(5);
d=pars(6); q=pars(7);

P0=inits(1); N0=inits(2);

% Define the parameter and initial value names and store them in vectors.
% Specify the parameter names. Note that these must have the same order as
% the parameter values themselves.
pnms = ["p1","p2","p3","n5", ...
        "r","s","q"];

% Specify the initial value names. Note that these must have the same order
% as the initial conditions themselves.
inms = ["P0","N0"];

% --------------------------------------------------------------------------------
% Set ODE Solver and Output Options
%% -------------------------------------------------------------------------------
% Define the initial and ending integration times, and a fixed time step,
% if desired.
tIni = 0;
tFin = 1e1;
dt = 0.005;

% Set the ODE solver and numerical integrator options.
solver = 'ode89';
optODE = odeset('RelTol',1e-14,'AbsTol',1e-14); %,'NonNegative',1:2);

% If first_last == 1, then integrate using only the first and last time
% points, otherwise integrate using a specified mesh.
first_last = 1;

% Choose to plot state variables in separate tiles or together.If
% plot_sep == 1, then the state time series are separated.
plot_sep = 0;

% Choose to make a manual plot that requires generating and storing time
% series data by hand, and uncommenting the desired code blocks below.
% If manu_plot == 1, then the automatically generated figure for a single
% trajectory will be skipped but the ODE system will still be solved.
manu_plt = 0;

% If desired, parameters or initial values using their names. Setting
% par_chg == 1 will affect the study model and plot title accordingly.
par_chg = 1;
    
% Specify the model parameter names to be altered and their values, if
% desired.
chp = ["p1" "n5" "P0" "N0"];

% % Steady State Types
% chpval = [45 5 0.5 0]; % Health: Store result as o1
% chpval = [150 0.2 0.5 0]; % IMD: Store result as o2
chpval = [50 5 0.5 0]; % PMD: Store result as o3
% tFin = 2;

% % Harmonic Cycle to Relaxation Cycle Transition
% chpval = [125.1 0.34025 0.1 0]; % Harmonic: Store result as o1
% chpval = [125.1 0.3405 0.1 0]; % Relaxation: Store result as o2
% tFin = 1e4;

% --------------------------------------------------------------------------------
% Change Model Parameters if Necessary
%% ------------------------------------------------------------------------------
% If desired, change baseline parameters using their names. Setting par_chg
% == 1 will affect the study model and plot title accordingly. Specify the
% parameters and initial values to change by name. If par_chg ~= 1, then
% these quantities will keep their predefined baseline values.
if par_chg == 1

    % Change the specified model parameters and initial conditions
    % accordingly, and differentiate between model parameters and initial
    % conditions.
    % Loop through the specified parameters or initial conditions to be
    % changed.
    for h = 1:length(chpval)
        
        % Determine whether each is a parameter or an initial condition.
        if ismember(chp(h),pnms) == 1
            
            % Change the parameter value.
            pars(pnms == chp(h)) = chpval(h);
            
        else
            
            % Change the initial condition value.
            inits(inms == chp(h)) = chpval(h);
            
        end
        
    end
    
end

% --------------------------------------------------------------------------------
% Solve the Differential Equation System
%% ------------------------------------------------------------------------------
% Check whether an adaptive integration step size ought to be used.
if first_last == 1
    
    % Integrate using an adaptive step size.
    out = pn_system_dimensionless([tIni tFin],inits,pars, ...
             solver,optODE);

% Otherwise a fixed integration step size will be used.
else

    % Integrate using a fixed step size.
    out = pn_system_dimensionless(tIni:dt:tFin,inits,pars, ...
             solver,optODE);

end

% --------------------------------------------------------------------------------
% Plot the Model Output
%% -------------------------------------------------------------------------------
% Plot the model trajectories.
% Set the plot window.
xlMini = min(tIni,tFin);
xlMaxi = max(tIni,tFin);
xlMin = xlMini;
xlMax = xlMaxi;
    
% Examine whether a presentation plot is to be produced.
if (plot_sep == 1) && (manu_plt ~= 1)

    % Fix subplots of the state dynamics in an array.
    figure('Renderer','painters','Position',[1000 1.25e3 1600 600])

    % dP/dt
    subplot(1,2,1)
    plot(out(:,1),out(:,2),'color',[0.8500, 0.3250, 0.0980], ...
                                                       'LineWidth',4)
    set(gca,'FontSize',32)
    xlabel('Time (t)','FontSize',36)
    ylabel('Pathogen (P)','FontSize',36)
    % grid on
    xlim([xlMin xlMax])

    % dN/dt
    subplot(1,2,2)
    plot(out(:,1),out(:,3),'color',[0.4660, 0.6740, 0.1880], ...
                                                       'LineWidth',4)
    set(gca,'FontSize',32)
    xlabel('Time (t)','FontSize',36)
    ylabel('Innate Immunity (N)','FontSize',36)
    % grid on
    xlim([xlMin xlMax])

    % Define a title.
        sgtitle(['p_1 = ' num2str(pars(1),16) ', n_5 = ' ...
            num2str(pars(4),16)],'FontSize',38);
    
% Otherwise a time series plot for a paper is desired.
elseif manu_plt ~= 1
    
    % Plot both dynamics in a signel window.
    figure('Position',[6e2 5e2 1200 900])
    
    % Turn hold on to allow for overlaying plots.
    hold on
    
    % dP/dt
    plot(out(:,1),out(:,2),'Color',[0.4940 0.1840 0.5560],'LineWidth',4)
    
    % dN/dt
    plot(out(:,1),out(:,3),'-.','Color',[0.9290 0.6940 0.1250], ...
                                                             'LineWidth',4)
    
    % Label the axes.
    xlabel('Time (t)','FontSize',28.6)
    ylabel('Pathogen (P) and innate response (N)','FontSize',28.6)
    
    % Set the horizontal axis limits.
    xlim([xlMin xlMax])
    
    % Set the vertical axis limits.
    ylim([min([out(:,2); out(:,3)]) max([out(:,2); out(:,3)])])
    
    % Define a title.
    title(['p_1 = ' num2str(pars(1),16) ', n_5 = ' ...
            num2str(pars(4),16)],'FontSize',28.6)
    
    % Create a legend.
    legend('P(t)','N(t)','Location','best');
    
    % Set the default plot font size.
    set(gca,'FontSize',26)
    
    % Turn the plot hold off.
    hold off
    
end

% --------------------------------------------------------------------------------
% Manual Plot For Two-Tiled Time Series With Three Overlain Orbits
%% -------------------------------------------------------------------------------
% % Define colors for each qualitative outcome.
% col1 = [0 0.4470 0.7410];
% col2 = [0.9290 0.6940 0.1250];
% col3 = [0.6350 0.0780 0.1840];
% 
% % Define line styles for each qualitative outcome.
% ls1 = '-';
% ls2 = '--';
% ls3 = ':';
% 
% % Plot multiple dynamics in a single figure.
% figure('Renderer','painters','Position',[6e2 5e2 1200 900])
% tiledlayout(2,1,'Padding','none','TileSpacing','compact');
% 
% % dP/dt
% nexttile
% plot(o1(:,1),o1(:,2),ls1,'color',col1,'LineWidth',4)
% hold on
% plot(o2(:,1),o2(:,2),ls2,'color',col2,'LineWidth',4)
% hold on
% plot(o3(:,1),o3(:,2),ls3,'color',col3,'LineWidth',4)
% hold off
% set(gca,'FontSize',32,'xticklabel',[])
% % ylabel('Pathogen (P)','FontSize',21)
% ylabel('P(t)','FontSize',36)
% % grid on
% xlim([xlMin xlMax])
% 
% % dN/dt
% nexttile
% plot(o1(:,1),o1(:,3),ls1,'color',col1,'LineWidth',4)
% hold on
% plot(o2(:,1),o2(:,3),ls2,'color',col2,'LineWidth',4)
% hold on
% plot(o3(:,1),o3(:,3),ls3,'color',col3,'LineWidth',4)
% hold off
% set(gca,'FontSize',32,'xticklabel',[])
% % ylabel('Innate immunity (N)','FontSize',21)
% ylabel('N(t)','FontSize',36)
% % grid on
% xlim([xlMin xlMax])
% 
% % Set the legend.
% leg = legend('Health','IMD','PMD','Orientation','horizontal', ...
%                                                        'Location','north');
% leg.Layout.Tile = 'north';

% --------------------------------------------------------------------------------
% Manual Plot For Two-Tiled Time Series With Two Separate Orbits
%% -------------------------------------------------------------------------------
% % Define colors for each qualitative outcome.
% col1 = '0 0.4470 0.7410]';
% col2 = '0.6350 0.0780 0.1840';
% 
% % Define line styles for each qualitative outcome.
% ls1 = '-';
% ls2 = ':';
% 
% % Set the horizontal axis plot limits.
% xLims = [9100 9800];
% 
% % Plot multiple dynamics in a single figure.
% figure('Renderer','painters','Position',[6e2 5e2 1200 900])
% tiledlayout(2,1,'Padding','none','TileSpacing','compact');
% colororder({col1,col2});
% 
% % Harmonic oscillations
% ax1 = nexttile;
% yyaxis left
% plot(o1(:,1),o1(:,2),ls1,'LineWidth',4)
% ylabel('P(t)','FontSize',36)
% % ylabel('Pathogen (P)','FontSize',21)
% hold on
% yyaxis right
% plot(o1(:,1),o1(:,3),ls2,'LineWidth',4)
% ylabel('N(t)','FontSize',36)
% % ylabel('Innate immunity (N)','FontSize',21)
% hold off
% % title('Harmonic cycles: (p_1,n_5) = (125.1,0.34025)')
% set(gca,'FontSize',32,'xticklabel',[])
% % grid on
% xlim(xLims)
% 
% % Relxation oscillations
% ax2 = nexttile;
% yyaxis left
% plot(o2(:,1),o2(:,2),ls1,'color',col1,'LineWidth',4)
% ylabel('P(t)','FontSize',36)
% % ylabel('Pathogen (P)','FontSize',21)
% hold on
% yyaxis right
% plot(o2(:,1),o2(:,3),ls2,'color',col2,'LineWidth',4)
% ylabel('N(t)','FontSize',36)
% % ylabel('Innate immunity (N)','FontSize',21)
% hold off
% % title('Relaxation cycles: (p_1,n_5) = (125.1,0.3405)')
% set(gca,'FontSize',32)
% % grid on
% xlim(xLims)
% 
% xlabel('Time (t)','FontSize',36)