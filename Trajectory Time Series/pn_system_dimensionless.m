% --------------------------------------------------------------------------------
% Define a Dimensionless PN-System Function for Numerical Integration
% --------------------------------------------------------------------------------
% Define a function that takes as inputs a parameter list, a vector of initial
% conditions, and the time sequence of which to integrate over.
function out = pn_system_dimensionless(times,inits,params, ...
                                                   solver,options,varargin)
    
    % The base model parameters
    p1=params(1); p2=params(2); p3=params(3); n5=params(4);
    % The scaled model parameters.
    r=params(5); s=params(6); q=params(7);
    
    % The model initial conditions
    p0=inits(1); n0=inits(2);
    
    % Functions for simplifying the differential equations code.
    Hill = @(u,max,half,powr) (max*u^powr)/(half^powr+u^powr);
    
    % The immune system model system.
    sys = @(t,x) [
                  % dp/dt
                  p1*x(1)*(1-x(1)) ...
                    - p2*x(1)/(1+p3*x(1)) ...
                    - q*x(1)*x(2);
                  % dn/dt
                  Hill(r*x(1)+s*x(2),1,1,1) ...
                    - n5*x(2)
                  ];
    
    % Proceed if the ODE solver events option is empty.
    if isempty(options.Events)
        
        % If ode23 is specified, then continue.
        if strcmp(solver,'ode23')
            
            % Solve the system using the desired integrator.
            [t,x] = ode23(sys,times,[p0 n0],options);
            
        % If ode113 is specified, then continue.
        elseif strcmp(solver,'ode113')
            
            % Solve the system using the desired integrator.
            [t,x] = ode113(sys,times,[p0 n0],options);
            
        % If ode15s is specified, then continue.
        elseif strcmp(solver,'ode15s')
            
            % Solve the system using the desired integrator.
            [t,x] = ode15s(sys,times,[p0 n0],options);
            
        % If ode23s is specified, then continue.
        elseif strcmp(solver,'ode23s')
            
            % Solve the system using the desired integrator.
            [t,x] = ode15s(sys,times,[p0 n0],options);
            
        % If ode89 is specified, then continue.
        elseif strcmp(solver,'ode89')
            
            % Solve the system using the desired integrator.
            [t,x] = ode89(sys,times,[p0 n0],options);
            
        % If ode78 is specified, then continue.
        elseif strcmp(solver,'ode78')
            
            % Solve the system using the desired integrator.
            [t,x] = ode78(sys,times,[p0 n0],options);
            
        % If ode45s is specified or otherwise, then continue.
        else
            
            % Solve the system using the desired integrator.
            [t,x] = ode45(sys,times,[p0 n0],options);
            
        end
        
        % Return the integration times and the resulting system solutions.
        out = [t,x];
	
    % Otherwise, an event is called for and proceed accordingly.
    else
        
        % If ode23 is specified, then continue.
        if strcmp(solver,'ode23')
            
            % Solve the system using the desired integrator.
            [t,x,te,xe,ie] = ode23(sys,times,[p0 n0],options);
            
        % If ode113 is specified, then continue.
        elseif strcmp(solver,'ode113')
            
            % Solve the system using the desired integrator.
            [t,x,te,xe,ie] = ode113(sys,times,[p0 n0],options);
            
        % If ode15s is specified, then continue.
        elseif strcmp(solver,'ode15s')
            
            % Solve the system using the desired integrator.
            [t,x,te,xe,ie] = ode15s(sys,times,[p0 n0],options);
            
        % If ode23s is specified, then continue.
        elseif strcmp(solver,'ode23s')
            
            % Solve the system using the desired integrator.
            [t,x,te,xe,ie] = ode15s(sys,times,[p0 n0],options);
            
        % If ode89 is specified, then continue.
        elseif strcmp(solver,'ode89')
            
            % Solve the system using the desired integrator.
            [t,x,te,xe,ie] = ode89(sys,times,[p0 n0],options);
            
        % If ode78 is specified, then continue.
        elseif strcmp(solver,'ode78')
            
            % Solve the system using the desired integrator.
            [t,x,te,xe,ie] = ode78(sys,times,[p0 n0],options);
            
        % If ode45s is specified or otherwise, then continue.
        else
            
            % Solve the system using the desired integrator.
            [t,x,te,xe,ie] = ode45(sys,times,[p0 n0],options);
            
        end
        
        % Store the number of the integrator solution points.
        lsol = length(t);
        
        % Store the number of events.
        levt = length(te);
        
        % If the number of integrator solution points are larger than or
        % equal to the number of events, proceed to format the output
        % accordingly.
        if lsol == levt
            
            % Return the integrator and event outputs.
            out = [t,x,te,xe,ie];
            
        % Otherwise if the number of integrator solution points are larger
        % than or equal to the number of events, proceed to format the
        % output accordingly.
        elseif lsol > levt
            
            % Create a matrix of NaN entries with the number or rows equal
            % to the integrator time output and four columns for the
            % events output.
            tout = nan(lsol,4);
            
            % Replace the former entries of each column with the event
            % times, state variable values, and indices respectively.
            tout(1:levt,1) = te;
            tout(1:levt,2:3) = xe;
            tout(1:levt,4) = ie;
            
            % Return the integration times, the resulting system solutions,
            % the event times, the event solution values, and the event
            % indices.
            out = [t,x,tout];
            
        % Otherwise there are more events than integrator solution points
        % and we format the output accordingly.
        else
            
            % Create a matrix of NaN entries with the number or rows equal
            % to the event time output and three columns for the solution
            % output.
            tout = nan(levt,3);
            
            % Replace the former entries of each column with the solution
            % times and state variable values.
            tout(1:lsol,1) = t;
            tout(1:lsol,2:3) = x;
            
            % Return the integration times, the resulting system solutions,
            % the event times, the event solution values, and the event
            % indices.
            out = [tout,te,xe,ie];
            
        end
        
    end
    
end