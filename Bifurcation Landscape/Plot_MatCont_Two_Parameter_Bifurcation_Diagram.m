%% Set the working directory to the source file location.
cd 

%% Set the decimal precision displayed.
format longG % short
format compact

%% Clear the workspace.
clear

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Plot MatCont Two-Parameter Bifurcation Diagrams
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% --------------------------------------------------------------------------------
% Import the MatCont Curve Data and Create Associated Labels
%% -------------------------------------------------------------------------------
% Create a custom list of MAT file names to be imported in an array.
% The dimensionless model bifurcation diagram.
mcdat = [
         "LP Curve 1.mat" ...
         "LP Curve 2.mat" ...
         "LP Curve 3.mat" ...
         "LP Curve 4.mat" ...
         "Lower AH Curve 1.mat" ...
         "Lower AH Curve 2.mat" ...
         "Upper AH Curve.mat" ...
         "Lower Hom Curve 1.mat" ...
         "Lower Hom Curve 2.mat" ...
         "Upper Hom Curve 1.mat" ...
         "Upper Hom Curve 2.mat" ...
         "LPC Curve 1.mat" ...
         ];

% Import the extra LPC curve data.
load("LPC Curve 2.mat")
% Take a subset of the extra LPC curve.
LPCex = x((end-1):end,(197 < x((end-1),:)) & (x((end-1),:) < 225));
LPCex = LPCex(:,end);

% % Load the LPC curve calculated with the proprietary shooting method.
load('LPC From Integration.mat')

% --------------------------------------------------------------------------------
% Set Up the Plot Specifications
%% -------------------------------------------------------------------------------
% Define the plot limits.
hlim = [0 350];
vlim = [0 8];

% Define the horizontal and vertical axis names.
axh = "Pathogen growth rate (p_1)";
axv = "Neutrophil decay rate (n_5)";

% Define the default plot axes font size.
axfsz = 32;

% Define the axes labels font sizes.
axfh = 36;
axfv = axfh;

% Define the bifurcation point label font size.
bplfsz = 26;

% Define figure position and size.
fgps = [1e2 500 1200 900];

% Define line or point colors for each curve or point type.
clLP = '#FF1493';
clH = [0 0.4470 0.7410];
clNS = [0 0.4470 0.7410];
clLPC = [0.4940 0.1840 0.5560];
clHom = 'black';
clBP = [0.6350 0.0780 0.1840];
clBT = [0 0.4470 0.7410];
clNSS = 'black';
clPF = [0.6350 0.0780 0.1840];
clDBP = [0.6350 0.0780 0.1840];
clCP = '#FF1493';
clGH = [0 0.4470 0.7410];

% Define line style for each curve or point type.
lsLP = '-';
lsH = '-';
lsNS = '--';
lsLPC = '-';
lsHom = '-';
lsBP = '-';
lsBT = 'none';
lsNSS = 'none';
lsPF = 'none';
lsDBP = 'none';
lsCP = 'none';
lsGH = 'none';

% Define the line width for each curve type.
LWC = 4;

lwcLP = LWC;
lwcH = LWC;
lwcNS = LWC;
lwcLPC = LWC;
lwcHom = LWC;
lwcBP = LWC;
lwcBT = LWC;
lwcNSS = LWC;
lwcPF = LWC;
lwcDBP = LWC;
lwcCP = LWC;
lwcGH = LWC;

% Define the line width for each point type.
LWP = 3;

lwpLP = LWP;
lwpH = LWP;
lwpNS = LWP;
lwpLPC = LWP;
lwpHom = LWP;
lwpBP = LWP;
lwpBT = LWP;
lwpNSS = LWP;
lwpPF = LWP;
lwpDBP = LWP;
lwpCP = LWP;
lwpGH = LWP;

% Define marker styles for each curve or point type.
msLP = 'none';
msH = 'none';
msNS = 'none';
msLPC = 'none';
msHom = 'none';
msBP = 'none';
msBT = 'o';
msNSS = 'o';
msPF = 'diamond';
msDBP = 'square';
msCP = 'diamond';
msGH = 'diamond';

% Define the marker size for each curve or point type.
MKSZ1 = 1;
MKSZ2 = 13;

mzLP = MKSZ1;
mzH = MKSZ1;
mzNS = MKSZ1;
mzLPC = MKSZ1;
mzHom = MKSZ1;
mzBP = MKSZ1;
mzBT = MKSZ2;
mzNSS = MKSZ2;
mzPF = MKSZ2;
mzDBP = MKSZ2;
mzCP = MKSZ2;
mzGH = MKSZ2;

% Define the marker face color for each curve or point type.
mfLP = 'none';
mfH = 'none';
mfNS = 'none';
mfLPC = 'none';
mfHom = 'none';
mfBP = 'none';
mfBT = '#87CEFA';
mfNSS = '#D3D3D3';
mfPF = '#FFA07A';
mfDBP = '#FFA07A';
mfCP = '#FFD9E5';
mfGH = '#87CEFA';

% --------------------------------------------------------------------------------
% Populate Plot Option Structures
%% -------------------------------------------------------------------------------
% Create an empty object that will be a plot axes structure.
axs = [];

% Populate the axis labels.
axs.fig.hlab = axh;
axs.fig.vlab = axv;

% Populate the default plot axes font size.
axs.fig.font = axfsz;

% Populate the axes labels font sizes.
axs.fig.hfont = axfh;
axs.fig.vfont = axfv;

% Populate the bifurcation point label font size.
axs.fig.bpfont = bplfsz;

% Populate figure position and size.
axs.fig.position = fgps;

% Populate the plot limits.
axs.fig.hlim = hlim;
axs.fig.vlim = vlim;

% Create an empty object that will be a plot options structure.
ops = [];

% Populate colors for each curve and point type.
ops.LP.color = clLP;
ops.H.color = clH;
ops.NS.color = clNS;
ops.LPC.color = clLPC;
ops.Hom.color = clHom;
ops.BP.color = clBP;
ops.BT.color = clBT;
ops.NSS.color = clNSS;
ops.PF.color = clPF;
ops.DBP.color = clDBP;
ops.CP.color = clCP;
ops.GH.color = clGH;

% Populate styles for each curve and point type.
ops.LP.style = lsLP;
ops.H.style = lsH;
ops.NS.style = lsNS;
ops.LPC.style = lsLPC;
ops.Hom.style = lsHom;
ops.BP.style = lsBP;
ops.BT.style = lsBT;
ops.NSS.style = lsNSS;
ops.PF.style = lsPF;
ops.DBP.style = lsDBP;
ops.CP.style = lsCP;
ops.GH.style = lsGH;

% Populate the line width for each curve type.
ops.LP.widthc = lwcLP;
ops.H.widthc = lwcH;
ops.NS.widthc = lwcNS;
ops.LPC.widthc = lwcLPC;
ops.Hom.widthc = lwcHom;
ops.BP.widthc = lwcBP;
ops.BT.widthc = lwcBT;
ops.NSS.widthc = lwcNSS;
ops.PF.widthc = lwcPF;
ops.DBP.widthc = lwcDBP;
ops.CP.widthc = lwcCP;
ops.GH.widthc = lwcGH;

% Populate the line width for each point type.
ops.LP.widthp = lwpLP;
ops.H.widthp = lwpH;
ops.NS.widthp = lwpNS;
ops.LPC.widthp = lwpLPC;
ops.Hom.widthp = lwpHom;
ops.BP.widthp = lwpBP;
ops.BT.widthp = lwpBT;
ops.NSS.widthp = lwpNSS;
ops.PF.widthp = lwpPF;
ops.DBP.widthp = lwpDBP;
ops.CP.widthp = lwpCP;
ops.GH.widthp = lwpGH;

% Populate the marker style for each curve and point type.
ops.LP.marker = msLP;
ops.H.marker = msH;
ops.NS.marker = msNS;
ops.LPC.marker = msLPC;
ops.Hom.marker = msHom;
ops.BP.marker = msBP;
ops.BT.marker = msBT;
ops.NSS.marker = msNSS;
ops.PF.marker = msPF;
ops.DBP.marker = msDBP;
ops.CP.marker = msCP;
ops.GH.marker = msGH;

% Populate the marker size for each curve and point type.
ops.LP.size = mzLP;
ops.H.size = mzH;
ops.NS.size = mzNS;
ops.LPC.size = mzLPC;
ops.Hom.size = mzHom;
ops.BP.size = mzBP;
ops.BT.size = mzBT;
ops.NSS.size = mzNSS;
ops.PF.size = mzPF;
ops.DBP.size = mzDBP;
ops.CP.size = mzCP;
ops.GH.size = mzGH;

% Populate the marker face color for each curve and point type.
ops.LP.face = mfLP;
ops.H.face = mfH;
ops.NS.face = mfNS;
ops.LPC.face = mfLPC;
ops.Hom.face = mfHom;
ops.BP.face = mfBP;
ops.BT.face = mfBT;
ops.NSS.face = mfNSS;
ops.PF.face = mfPF;
ops.DBP.face = mfDBP;
ops.CP.face = mfCP;
ops.GH.face = mfGH;

% Create an empty matrix to store Bogdanov-Takens points.
btmat = [];

% Create an empty matrix to store neutrally stable homoclinic points.
nssmat = [];

% Create an empty matrix to store cusp points.
cpmat = [];

% Create an empty matrix to store generalized Hopf points.
ghmat = [];

% Create two string arrays that contain point label orientation
% directions.
ptlabv = ['top' 'middle' 'bottom'];
ptlabh = ['left' 'center' 'right'];

% --------------------------------------------------------------------------------
% Plot the Bifurcation Diagram
%% -------------------------------------------------------------------------------
% Plot the bifurcation diagram with custom plot options and bifurcation
% points.
fig = figure;

% Turn hold on to allow for overlaying plots.
hold on


% MAKE USE OF THE S STRUCTURE (LOOP VIA S(i)) TO DETECT SINGULARITY POINTS
% -------------------------------------------------------------------------
% Plot the MatCont Bifurcation Curves
% -------------------------------------------------------------------------
% Plot the curves or points and impose the specified settings.
for i = 1:numel(mcdat)

    % Read in the ith MatCont data file.
    load(mcdat(i))

    % Detect the curve type and plot it with the defined settings.
    % If the curve consists of limit points, proceed.
    if strcmp(func2str(globals.cds.curve),"limitpoint") == 1

        % Plot the limit point curve.
        lpcrv = plot(x(end-1,:),x(end,:));

        % Set the associated plot options.
        set(lpcrv,'color',ops.LP.color)
        set(lpcrv,'LineStyle',ops.LP.style)
        set(lpcrv,'LineWidth',ops.LP.widthc)
        set(lpcrv,'Marker',ops.LP.marker)
        set(lpcrv,'Markersize',ops.LP.size)
        set(lpcrv,'MarkerFacecolor',ops.LP.face)

        % Store the system dimension.
        sdim = globals.lpds.nphase;

        % Store the number of singularities detected, plus two for the
        % first and the last points on the curve.
        ns = numel(s);

        % If there are singularities, proceed.
        if ns > 2

            % Loop through the singularities.
            for j = 2:(ns-1)

                % If the singularity is a Bogdanov-Takens point, proceed.
                if strcmp(s(j).label,'BT')

                    % Store the data index of the cusp point.
                    btind = s(j).index;

                    % Store the parameter coordinates of the
                    % Bogdanov-Takens point.
                    btmat = [btmat; [x(sdim+1,btind) x(sdim+2,btind)]];

                end
                
                % If the singularity is a cusp point, proceed.
                if strcmp(s(j).label,'CP')

                    % Store the data index of the cusp point.
                    cpind = s(j).index;

                    % Store the parameter coordinates of the cusp point.
                    cpmat = [cpmat; [x(sdim+1,cpind) x(sdim+2,cpind)]];

                end

            end

        end

    % If the curve consists of Hopf points, proceed, and note that neutral
    % saddle curves are attempted to be distinguished from Hopf curves.
    elseif strcmp(func2str(globals.cds.curve),"hopf") == 1

        % Create a vector for neutral saddles detected by the Hopf
        % continuer; this will hold any singular point indices in addition
        % to the curve endpoints, in increasing order.
        nsmat = 1;

        % Plot the Hopf curve.
        hcrv = plot(x(end-2,:),x(end-1,:));

        % Store the system dimension.
        sdim = globals.hds.nphase;

        % Store the number of singularities detected, plus two for the
        % first and the last points on the curve.
        ns = numel(s);

        % If there are singularities, proceed.
        if ns > 2

            % Loop through the singularities.
            for j = 2:(ns-1)

                % If the singularity is a Bogdanov-Takens point, proceed.
                if strcmp(s(j).label,'BT')

                    % Store the data index of the Bogdanov-Takens point.
                    btind = s(j).index;

                    % Store the parameter coordinates of the
                    % Bogdanov-Takens point.
                    btmat = [btmat; [x(sdim+1,btind) x(sdim+2,btind)]];

                end

                % If the singularity is a generalized Hopf point, proceed.
                if strcmp(s(j).label,'GH')

                    % Store the data index of the generalized Hopf point.
                    ghind = s(j).index;

                    % Store the parameter coordinates of the generalized
                    % Hopf point.
                    ghmat = [ghmat; [x(end-2,ghind) x(end-1,ghind)]];

                end

                % Store the singularity index in the neutral saddle vector.
                nsmat = [nsmat s(j).index];

            end

            % Include the final curve point index in the nuetral saddle
            % vector.
            nsmat = [nsmat size(f,2)];

            % Store the Hopf curve eigenvalues less those assicated with
            % endpoints and singularities.
            ftemp = f;
            ftemp(:,nsmat) = [];

            % If all of the remaining eigenvalues are real, the bifurcation
            % curve actually contains neutral saddles.
            if isreal(ftemp)

                % Set the associated plot options.
                set(hcrv,'color',ops.NS.color)
                set(hcrv,'LineStyle',ops.NS.style)
                set(hcrv,'LineWidth',ops.NS.widthc)
                set(hcrv,'Marker',ops.NS.marker)
                set(hcrv,'Markersize',ops.NS.size)
                set(hcrv,'MarkerFacecolor',ops.NS.face)

            % Otherwise, the bifurcation curve contains Hopf points.
            else

                % Set the associated plot options.
                set(hcrv,'color',ops.H.color)
                set(hcrv,'LineStyle',ops.H.style)
                set(hcrv,'LineWidth',ops.H.widthc)
                set(hcrv,'Marker',ops.H.marker)
                set(hcrv,'Markersize',ops.H.size)
                set(hcrv,'MarkerFacecolor',ops.H.face)

            end

        % Then there are no singularities. 
        else

            % Include the final curve point index in the nuetral saddle
            % vector.
            nsmat = [nsmat size(f,2)];

            % Store the Hopf curve eigenvalues less those assicated with
            % endpoints.
            ftemp = f;
            ftemp(:,nsmat) = [];

            % If all of the remaining eigenvalues are real, the bifurcation
            % curve actually contains neutral saddles.
            if isreal(ftemp)

                % Set the associated plot options.
                set(hcrv,'color',ops.NS.color)
                set(hcrv,'LineStyle',ops.NS.style)
                set(hcrv,'LineWidth',ops.NS.widthc)
                set(hcrv,'Marker',ops.NS.marker)
                set(hcrv,'Markersize',ops.NS.size)
                set(hcrv,'MarkerFacecolor',ops.NS.face)

            % Otherwise, the bifurcation curve contains Hopf points.
            else

                % Set the associated plot options.
                set(hcrv,'color',ops.H.color)
                set(hcrv,'LineStyle',ops.H.style)
                set(hcrv,'LineWidth',ops.H.widthc)
                set(hcrv,'Marker',ops.H.marker)
                set(hcrv,'Markersize',ops.H.size)
                set(hcrv,'MarkerFacecolor',ops.H.face)

            end

        end

    % If the curve consists of homiclinic points, proceed.
    elseif strcmp(func2str(globals.cds.curve),"homoclinic") == 1

        % Plot the homoclinic curve.
        homcrv = plot(x(end-5,:),x(end-4,:));

        % Set the associated plot options.
        set(homcrv,'color',ops.Hom.color)
        set(homcrv,'LineStyle',ops.Hom.style)
        set(homcrv,'LineWidth',ops.Hom.widthc)
        set(homcrv,'Marker',ops.Hom.marker)
        set(homcrv,'Markersize',ops.Hom.size)
        set(homcrv,'MarkerFacecolor',ops.Hom.face)

        % Store the number of singularities detected, plus two for the
        % first and the last points on the curve.
        ns = numel(s);

        % Create an empty string array to store the singularity labels.
        slbls = strings(1,ns-2);

        % Store the system dimension.
        sdim = globals.homds.nphase;

        % If there are singularities, proceed.
        if ns > 2

            % Loop through the singularities.
            for j = 2:(ns-1)

                % If the singularity is a neutral saddle homoclinc,
                % proceed.
                if strcmp(s(j).label,'NS ')

                    % Store the label name.
                    slbls(j-1) = s(j).label;

                    % Store the data index of the neutral saddle homoclinc.
                    nssind = s(j).index;

                    % Store the parameter coordinates of the neutral saddle
                    % homoclinc.
                    nssmat = [nssmat; [x(end-5,nssind) x(end-4,nssind)]];

                end

                % If the singularity is an orbit-flip with respect to
                % the unstable manifold, proceed.
                if strcmp(s(j).label,'OFU')

                    % Store the label name.
                    slbls(j-1) = s(j).label;

                end

                % If the singularity is an inclination-Flip with respect
                % to the unstable manifold, proceed.
                if strcmp(s(j).label,'IFU')

                    % Store the label name.
                    slbls(j-1) = s(j).label;

                end

            end

        end

        % If a neutral saddle was not detected on the homoclinic curve,
        % then check to see if one may exist and estimate its location if
        % possible.
        % If the matrix of label names is empty, then proceed.
        if isempty(slbls)

            % Store the system dimension.
            sdim = globals.homds.nphase;

            % Sum the eigenvalues to produce the jacobian traces.
            jtrc = sum(f((end-sdim+1):end,:));

            % If there are both positive and negative traces, then
            % proceed to find the zeros.
            if (sum(jtrc < 0) ~= 0) && (sum(jtrc > 0) ~= 0)

                % Store the number of jacobian traces.
                ntrc = numel(jtrc);

                % Find all vector indices where the trace changes signs
                % as the primary parameter increases.
                zind = find(diff(jtrc > 0));

                % Loop through all of the zero estimates.
                for j = 1:numel(zind)

                    % Consider a ball around the trace zero crossing
                    % index and store the interval lower and upper
                    % bounds.
                    zlb = zind-2;
                    zub = zind+2;

                    % If the lower bound is less than 1, proceed.
                    if zlb < 1

                        % Calculate the number of indices that are less
                        % than 1.
                        zshft = 1-zlb;

                        % Set the lower bound to 1.
                        zlb = 1;

                        % Add the number of lost indices to the upper
                        % bound index.
                        zub = zub+zshft;

                        % If the upper bound is greater than the number
                        % of jacobian traces, proceed.
                        if zub > ntrc

                            % Set the upper bound to the number of
                            % jacobian traces.
                            zub = ntrc;

                        end

                    end

                    % If the upper bound is greater than the number of
                    % jacobian traces, proceed.
                    if zub > ntrc

                        % Calculate the number of indices that are less.
                        % than 1.
                        zshft = zub-ntrc;

                        % Set the upper bound to the number of jacobian
                        % traces.
                        zub = ntrc;

                        % Subtract the number of lost indices from the
                        % lower bound index.
                        zlb = zlb-zshft;

                        % If the lower bound is less than 1, proceed.
                        if zlb < 1

                            % Set the lower bound to 1.
                            zlb = 1;

                        end

                    end

                    % Create linearly spaced points between the trace
                    % zero crossing ball bounds.
                    trcpts = zlb:(1/2^2):zub;

                    % Interpolate points into the jacobian trace data.
                    itrc = interp1(jtrc,trcpts,'linear');

                    % Estimate the interpolated data's zero jacobian
                    % trace's index.
                    izind = find(diff(itrc > 0));

                    % Spline interpolate values into the primary
                    % parameter data.
                    ipar1 = interp1(xtemp(end-5,:),trcpts,'linear');

                    % Spline interpolate values into the secondary
                    % parameter data.
                    ipar2 = interp1(xtemp(end-4,:),trcpts,'linear');

                    % % Note that changing the interpolation method or
                    % % iterating the process may produce more accurate
                    % % estimates; the primary things to note are
                    % % deviations from the data caused by the
                    % % interpolation.

                    % Store the neutral saddle homoclinc point.
                    nssmat = [nssmat; ...
                                 [mean([ipar1(izind) ipar1(izind+1)]) ...
                                   mean([ipar2(izind) ipar2(izind+1)])]];

                end

            end

        % If the matrix of label names does not contain a neutral saddle
        % homoclinc point, then proceed.
        elseif sum(slbls == 'NS ') == 0

            % Store the system dimension.
            sdim = globals.homds.nphase;

            % Sum the eigenvalues to produce the jacobian traces.
            jtrc = sum(f((end-sdim+1):end,:));

            % If there are both positive and negative traces, then
            % proceed to find the zeros.
            if (sum(jtrc < 0) ~= 0) && (sum(jtrc > 0) ~= 0)

                % Store the number of jacobian traces.
                ntrc = numel(jtrc);

                % Find all vector indices where the trace changes signs
                % as the primary parameter increases.
                zind = find(diff(jtrc > 0));

                % Loop through all of the zero estimates.
                for j = 1:numel(zind)

                    % Consider a ball around the trace zero crossing
                    % index and store the interval lower and upper
                    % bounds.
                    zlb = zind-2;
                    zub = zind+2;

                    % If the lower bound is less than 1, proceed.
                    if zlb < 1

                        % Calculate the number of indices that are less
                        % than 1.
                        zshft = 1-zlb;

                        % Set the lower bound to 1.
                        zlb = 1;

                        % Add the number of lost indices to the upper
                        % bound index.
                        zub = zub+zshft;

                        % If the upper bound is greater than the number
                        % of jacobian traces, proceed.
                        if zub > ntrc

                            % Set the upper bound to the number of
                            % jacobian traces.
                            zub = ntrc;

                        end

                    end

                    % If the upper bound is greater than the number of
                    % jacobian traces, proceed.
                    if zub > ntrc

                        % Calculate the number of indices that are less.
                        % than 1.
                        zshft = zub-ntrc;

                        % Set the upper bound to the number of jacobian
                        % traces.
                        zub = ntrc;

                        % Subtract the number of lost indices from the
                        % lower bound index.
                        zlb = zlb-zshft;

                        % If the lower bound is less than 1, proceed.
                        if zlb < 1

                            % Set the lower bound to 1.
                            zlb = 1;

                        end

                    end

                    % Create linearly spaced points between the trace
                    % zero crossing ball bounds.
                    trcpts = zlb:(1/2^2):zub;

                    % Interpolate points into the jacobian trace data.
                    itrc = interp1(jtrc,trcpts,'linear');

                    % Estimate the interpolated data's zero jacobian
                    % trace's index.
                    izind = find(diff(itrc > 0));

                    % Spline interpolate values into the primary
                    % parameter data.
                    ipar1 = interp1(xtemp(end-5,:),trcpts,'linear');

                    % Spline interpolate values into the secondary
                    % parameter data.
                    ipar2 = interp1(xtemp(end-4,:),trcpts,'linear');

                    % % Note that changing the interpolation method or
                    % % iterating the process may produce more accurate
                    % % estimates; the primary things to note are
                    % % deviations from the data caused by the
                    % % interpolation.

                    % Store the neutral saddle homoclinc point.
                    nssmat = [nssmat; ...
                                 [mean([ipar1(izind) ipar1(izind+1)]) ...
                                   mean([ipar2(izind) ipar2(izind+1)])]];

                end

            end

        end

    % If the curve consists of bifurcation points, proceed.
    elseif strcmp(func2str(globals.cds.curve),"bifurcationpoint") == 1



    % If the curve consists of limit points of cycles, proceed.
    elseif strcmp(func2str(globals.cds.curve),"limitpointcycle") == 1

        % Plot the limit point of cycles curve.
        lpccrv = plot(x(end-1,:),x(end,:));

        % Set the associated plot options.
        set(lpccrv,'color',ops.LPC.color)
        set(lpccrv,'LineStyle',ops.LPC.style)
        set(lpccrv,'LineWidth',ops.LPC.widthc)
        set(lpccrv,'Marker',ops.LPC.marker)
        set(lpccrv,'Markersize',ops.LPC.size)
        set(lpccrv,'MarkerFacecolor',ops.LPC.face)

    end

end

% -------------------------------------------------------------------------
% Plot User-Defined Bifurcation Curves
% -------------------------------------------------------------------------
% Plot the bifurcation curves calculated manually for the dimensionless
% model.
% The horizontal bifurcation point line.
ax = gca();
bpcrv1 = plot(linspace(hlim(1),hlim(2),50),ones(1,50).*49/222);
% The vertical bifurcation point line.
bpcrv2 = plot([125 125],ylim(ax));
% Store the domain of the nonlinear bifurcation point curve.
bp3vls = 125:0.1:hlim(2);
% The nonlinear bifurcation point curve.
bpcrv3 = plot(bp3vls,(49/222)*(8820/37)./(8820/37+(49/222).*(bp3vls-125)));
% The limit point of cycles shooting method curve.
lpccrv1 = plot(p1LPCa,n5LPCa);
% The limit point of cycles connection curve.
lpccrv2 = plot([nssmat(1) p1LPCa(1)],[nssmat(2) n5LPCa(1)]);
% The limit point of cycles extra MatCont curve.
lpccrv3 = plot(LPCex(1,:),LPCex(2,:));

% Set the associated plot options.
% The horizontal bifurcation point line plot options.
set(bpcrv1,'color',ops.BP.color)
set(bpcrv1,'LineStyle',ops.BP.style)
set(bpcrv1,'LineWidth',ops.BP.widthc)
% The vertical bifurcation point line plot options.
set(bpcrv2,'color',ops.BP.color)
set(bpcrv2,'LineStyle',ops.BP.style)
set(bpcrv2,'LineWidth',ops.BP.widthc)
% The nonlinear bifurcation point curve plot options.
set(bpcrv3,'color',ops.BP.color)
set(bpcrv3,'LineStyle',ops.BP.style)
set(bpcrv3,'LineWidth',ops.BP.widthc)
set(bpcrv3,'Marker',ops.BP.marker)
set(bpcrv3,'Markersize',ops.BP.size)
set(bpcrv3,'MarkerFacecolor',ops.BP.face)
% The limit point of cycles shooting method curve plot options.
set(lpccrv1,'color',ops.LPC.color)
set(lpccrv1,'LineStyle',ops.LPC.style)
set(lpccrv1,'LineWidth',ops.LPC.widthc)
set(lpccrv1,'Marker',ops.LPC.marker)
set(lpccrv1,'Markersize',ops.LPC.size)
set(lpccrv1,'MarkerFacecolor',ops.LPC.face)
% % The limit point of cycles extension curve plot options.
set(lpccrv2,'color',ops.LPC.color)
set(lpccrv2,'LineStyle',ops.LPC.style)
set(lpccrv2,'LineWidth',ops.LPC.widthc)
set(lpccrv2,'Marker',ops.LPC.marker)
set(lpccrv2,'Markersize',ops.LPC.size)
set(lpccrv2,'MarkerFacecolor',ops.LPC.face)
% The limit point of cycles extra MatCont curve plot options.
set(lpccrv3,'color',ops.LPC.color)
set(lpccrv3,'LineStyle',ops.LPC.style)
set(lpccrv3,'LineWidth',ops.LPC.widthc)
set(lpccrv3,'Marker',ops.LPC.marker)
set(lpccrv3,'Markersize',ops.LPC.size)
set(lpccrv3,'MarkerFacecolor',ops.LPC.face)

% -------------------------------------------------------------------------
% Plot the MatCont Bifurcation Points
% -------------------------------------------------------------------------
% Store the total number of rows in the Bogdanov-Takens point matrix.
tnbt = size(btmat,1);

% If at least one Bogdanov-Takens point was found, proceed.
if tnbt > 0

    % Loop through all of the Bogdanov-Takens points.
    for j = 1:tnbt

        % Plot the Bogdanov-Takens point.
        btpt = plot(btmat(j,1),btmat(j,2));

        % Label the Bogdanov-Takens point.
        text(btmat(j,1),btmat(j,2),'BT',"HorizontalAlignment", ...
            "right","VerticalAlignment","top","FontSize", ...
            axs.fig.bpfont,"Color",ops.BT.color);

        % Set the associated plot options.
        set(btpt,'color',ops.BT.color)
        set(btpt,'LineStyle',ops.BT.style)
        set(btpt,'LineWidth',ops.BT.widthp)
        set(btpt,'Marker',ops.BT.marker)
        set(btpt,'Markersize',ops.BT.size)
        set(btpt,'MarkerFacecolor',ops.BT.face)

    end

end

% Store the total number of rows in the neutrally stable homoclinic point
% matrix.
tnnss = size(nssmat,1);

% If at least one neutrally stable homoclinic point was found, proceed.
if tnnss > 0

    % Loop through all of the neutrally stable homoclinic points.
    for j = 1:tnnss

        % Plot the neutrally stable homoclinic point.
        nsspt = plot(nssmat(j,1),nssmat(j,2));

        % Label the neutrally stable homoclinic point.
        text(nssmat(j,1),nssmat(j,2),'NSS',"HorizontalAlignment", ...
          "center", "VerticalAlignment","top","FontSize", ...
            axs.fig.bpfont,"Color",ops.NSS.color);

        % Set the associated plot options.
        set(nsspt,'color',ops.NSS.color)
        set(nsspt,'LineStyle',ops.NSS.style)
        set(nsspt,'LineWidth',ops.NSS.widthp)
        set(nsspt,'Marker',ops.NSS.marker)
        set(nsspt,'Markersize',ops.NSS.size)
        set(nsspt,'MarkerFacecolor',ops.NSS.face)

    end

end

% Store the total number of rows in the cusp point matrix.
tncp = size(cpmat,1);

% If at least one cusp point was found, proceed.
if tncp > 0

    % Loop through all of the Bogdanov-Takens points.
    for j = 1:tncp

        % Plot the cusp point.
        cppt = plot(cpmat(j,1),cpmat(j,2));

        % Label the cusp point.
        text(cpmat(j,1),cpmat(j,2),'CP',"HorizontalAlignment", ...
           "center","VerticalAlignment","top","FontSize", ...
            axs.fig.bpfont,"Color",ops.CP.color);

        % Set the associated plot options.
        set(cppt,'color',ops.CP.color)
        set(cppt,'LineStyle',ops.CP.style)
        set(cppt,'LineWidth',ops.CP.widthp)
        set(cppt,'Marker',ops.CP.marker)
        set(cppt,'Markersize',ops.CP.size)
        set(cppt,'MarkerFacecolor',ops.CP.face)

    end

end

% Store the total number of rows in the generalized Hopf point matrix.
tngh = size(ghmat,1);

% If at least one generalized Hopf point was found, proceed.
if tngh > 0

    % Loop through all of the generalized Hopf points.
    for j = 1:tngh

        % Plot the generalized Hopf point.
        ghpt = plot(ghmat(j,1),ghmat(j,2));

        % Label the generalized Hopf point.
        text(ghmat(j,1),ghmat(j,2),'GH',"HorizontalAlignment", ...
           "center","VerticalAlignment","top","FontSize", ...
            axs.fig.bpfont,"Color",ops.GH.color);

        % Set the associated plot options.
        set(ghpt,'color',ops.GH.color)
        set(ghpt,'LineStyle',ops.GH.style)
        set(ghpt,'LineWidth',ops.GH.widthp)
        set(ghpt,'Marker',ops.GH.marker)
        set(ghpt,'Markersize',ops.GH.size)
        set(ghpt,'MarkerFacecolor',ops.GH.face)

    end

end

% -------------------------------------------------------------------------
% Plot User-Defined Bifurcation Points
% -------------------------------------------------------------------------
% The double bifurcation point.
dbppt = plot(125,49/222);

% Label the double bifurcation point.
text(125,49/222,'DBP',"HorizontalAlignment","center", ...
    "VerticalAlignment","top","FontSize", ...
    axs.fig.bpfont,"Color",ops.DBP.color);

% The double bifurcation point plot options.
set(dbppt,'color',ops.DBP.color)
set(dbppt,'LineStyle',ops.DBP.style)
set(dbppt,'LineWidth',ops.DBP.widthp)
set(dbppt,'Marker',ops.DBP.marker)
set(dbppt,'Markersize',ops.DBP.size)
set(dbppt,'MarkerFacecolor',ops.DBP.face)

% -------------------------------------------------------------------------
% Set the Plot General Options
% -------------------------------------------------------------------------
% Turn the plot hold off.
hold off

% Set the plot limits.
xlim(axs.fig.hlim)
ylim(axs.fig.vlim)

% Set the axes labels.
xlabel(axs.fig.hlab,'FontSize',axs.fig.hfont)
ylabel(axs.fig.vlab,'FontSize',axs.fig.vfont)

% Set the plot axes font size.
set(gca,'FontSize',axs.fig.font);

% Set figure position and size.
set(gcf,'Position',axs.fig.position);