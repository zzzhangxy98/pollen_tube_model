function varargout = ode15s_tight(f,tspan,y0,opts,varargin)
% ODE15S_TIGHT Set tolerances and step size without changing the capture event.
opts=odeset(opts,'RelTol',1e-7,'AbsTol',1e-9,'MaxStep',0.005);
[varargout{1:nargout}]=ode15s(f,tspan,y0,opts,varargin{:});
end
