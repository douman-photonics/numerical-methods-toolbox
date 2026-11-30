
%% Numerical Methods Toolbox
% Numerical implementation and comparison of classical methods.
%
% Methods:
%   Root finding:          Bisection, Newton-Raphson, Secant
%   Numerical integration: Trapezoidal, Simpson's 1/3
%   Differentiation:       Forward, Backward, Central
%   ODE solvers:           Euler, Heun, Runge-Kutta 4
%
% Author: Douman
% Field: Scientific Computing
% Version: 1.1

clear;
clc;
close all;

%% Problem setup

fprintf('\nNUMERICAL METHODS TOOLBOX\n');
fprintf('=========================\n');

tol = 1e-8;
maxIter = 100;

%% 1. Root finding

f = @(x) x.^3 - x - 2;
df = @(x) 3*x.^2 - 1;

a = 1;
b = 2;
x0 = 1.5;

fprintf('\nTest function: f(x) = x^3 - x - 2\n');

fprintf('\n1. Bisection Method\n');

[root_bis, iter_bis, conv_bis] = ...
    bisection(f,a,b,tol,maxIter);

fprintf('Root       : %.12f\n',root_bis);
fprintf('Iterations : %d\n',iter_bis);
fprintf('Residual   : %.3e\n',abs(f(root_bis)));
fprintf('Converged  : %d\n',conv_bis);

fprintf('\n2. Newton-Raphson Method\n');

[root_new, iter_new, conv_new] = ...
    newton_raphson(f,df,x0,tol,maxIter);

fprintf('Root       : %.12f\n',root_new);
fprintf('Iterations : %d\n',iter_new);
fprintf('Residual   : %.3e\n',abs(f(root_new)));
fprintf('Converged  : %d\n',conv_new);

fprintf('\n3. Secant Method\n');

[root_sec, iter_sec, conv_sec] = ...
    secant(f,1,2,tol,maxIter);

fprintf('Root       : %.12f\n',root_sec);
fprintf('Iterations : %d\n',iter_sec);
fprintf('Residual   : %.3e\n',abs(f(root_sec)));
fprintf('Converged  : %d\n',conv_sec);

%% 2. Numerical integration

fprintf('\n4. Numerical Integration\n');

g = @(x) sin(x);

I_exact = 2;
N_int = 1000;

I_trap = trapezoidal(g,0,pi,N_int);
I_simp = simpson13(g,0,pi,N_int);

fprintf('\nTrapezoidal Rule\n');
fprintf('Numerical value : %.12f\n',I_trap);
fprintf('Exact value     : %.12f\n',I_exact);
fprintf('Absolute error  : %.3e\n',abs(I_trap-I_exact));

fprintf('\nSimpson 1/3 Rule\n');
fprintf('Numerical value : %.12f\n',I_simp);
fprintf('Exact value     : %.12f\n',I_exact);
fprintf('Absolute error  : %.3e\n',abs(I_simp-I_exact));

%% 3. Numerical differentiation

fprintf('\n5. Numerical Differentiation\n');

x = pi/4;
h = 1e-4;

dg = @(x) cos(x);

d_forward = (g(x+h)-g(x))/h;
d_backward = (g(x)-g(x-h))/h;
d_central = (g(x+h)-g(x-h))/(2*h);

fprintf('Forward difference  : %.12f\n',d_forward);
fprintf('Backward difference : %.12f\n',d_backward);
fprintf('Central difference  : %.12f\n',d_central);
fprintf('Exact derivative    : %.12f\n',dg(x));

%% 4. Ordinary differential equations

fprintf('\n6. ODE Solvers\n');

% Test problem:
% dy/dt = -2y, y(0) = 1
% Exact solution: y(t) = exp(-2t)

ode = @(t,y) -2*y;

t0 = 0;
tf = 2;
y0 = 1;
N_ode = 100;

[t_euler,y_euler] = ...
    euler_method(ode,t0,tf,y0,N_ode);

[t_heun,y_heun] = ...
    heun_method(ode,t0,tf,y0,N_ode);

[t_rk4,y_rk4] = ...
    rk4_method(ode,t0,tf,y0,N_ode);

y_exact = exp(-2*tf);

fprintf('Exact solution : %.12f\n',y_exact);
fprintf('Euler          : %.12f\n',y_euler(end));
fprintf('Heun           : %.12f\n',y_heun(end));
fprintf('RK4            : %.12f\n',y_rk4(end));

fprintf('\nAbsolute errors\n');
fprintf('Euler : %.3e\n',abs(y_euler(end)-y_exact));
fprintf('Heun  : %.3e\n',abs(y_heun(end)-y_exact));
fprintf('RK4   : %.3e\n',abs(y_rk4(end)-y_exact));

%% 5. Root-finding figure

xx = linspace(0,2.2,400);

figure('Name','Root Finding','Color','w');

plot(xx,f(xx),'b','LineWidth',1.8);
hold on;
yline(0,'k--','LineWidth',1);
plot(root_bis,0,'ro','MarkerSize',8,'LineWidth',1.5);

xlabel('x');
ylabel('f(x)');
title('Root Finding');
legend('f(x)','Zero axis','Bisection root','Location','best');
grid on;
box on;

%% 6. Integration figure

xx = linspace(0,pi,400);

figure('Name','Numerical Integration','Color','w');

plot(xx,g(xx),'b','LineWidth',1.8);
hold on;
area(xx,g(xx),'FaceAlpha',0.2,'EdgeColor','none');

xlabel('x');
ylabel('sin(x)');
title('Numerical Integration');
grid on;
box on;

%% 7. ODE comparison figure

tt = linspace(t0,tf,400);
yy_exact = exp(-2*tt);

figure('Name','ODE Comparison','Color','w');

plot(tt,yy_exact,'k-','LineWidth',2);
hold on;
plot(t_euler,y_euler,'o','MarkerSize',4);
plot(t_heun,y_heun,'s','MarkerSize',4);
plot(t_rk4,y_rk4,'x','MarkerSize',4);

xlabel('Time');
ylabel('y(t)');
title('Numerical ODE Solutions');
legend('Exact','Euler','Heun','RK4','Location','best');
grid on;
box on;

fprintf('\n=========================\n');
fprintf('COMPUTATION COMPLETED\n');
fprintf('=========================\n');

%% Local functions

function [root,iter,converged] = bisection(f,a,b,tol,maxIter)

    validateattributes(tol,{'numeric'},{'scalar','positive','finite'});
    validateattributes(maxIter,{'numeric'},{'scalar','integer','positive'});

    fa = f(a);
    fb = f(b);

    if ~isfinite(fa) || ~isfinite(fb)
        error('Function values at interval endpoints must be finite.');
    end

    if fa == 0
        root = a;
        iter = 0;
        converged = true;
        return;
    end

    if fb == 0
        root = b;
        iter = 0;
        converged = true;
        return;
    end

    if sign(fa) == sign(fb)
        error('The interval must contain a sign change.');
    end

    converged = false;

    for iter = 1:maxIter

        c = a+(b-a)/2;
        fc = f(c);

        if ~isfinite(fc)
            error('Non-finite function evaluation.');
        end

        interval_error = (b-a)/2;

        if fc == 0 || ...
                (abs(fc) <= tol && interval_error <= tol)

            root = c;
            converged = true;
            return;
        end

        if sign(fa) ~= sign(fc)
            b = c;
            fb = fc;
        else
            a = c;
            fa = fc;
        end

    end

    root = a+(b-a)/2;

end

function [root,iter,converged] = newton_raphson(f,df,x0,tol,maxIter)

    x = x0;
    converged = false;

    for iter = 1:maxIter

        fx = f(x);
        dfx = df(x);

        if ~isfinite(fx) || ~isfinite(dfx)
            error('Non-finite function or derivative value.');
        end

        if abs(dfx) < eps
            error('Derivative is too close to zero.');
        end

        xnew = x-fx/dfx;

        if ~isfinite(xnew)
            error('Newton-Raphson generated a non-finite iterate.');
        end

        if abs(xnew-x) <= tol && abs(f(xnew)) <= tol
            root = xnew;
            converged = true;
            return;
        end

        x = xnew;

    end

    root = x;

end

function [root,iter,converged] = secant(f,x0,x1,tol,maxIter)

    converged = false;

    for iter = 1:maxIter

        f0 = f(x0);
        f1 = f(x1);

        denominator = f1-f0;

        if ~isfinite(f0) || ~isfinite(f1)
            error('Non-finite function evaluation.');
        end

        if abs(denominator) < eps
            error('Secant denominator is too close to zero.');
        end

        x2 = x1-f1*(x1-x0)/denominator;

        if ~isfinite(x2)
            error('Secant generated a non-finite iterate.');
        end

        if abs(x2-x1) <= tol && abs(f(x2)) <= tol
            root = x2;
            converged = true;
            return;
        end

        x0 = x1;
        x1 = x2;

    end

    root = x1;

end

function I = trapezoidal(f,a,b,N)

    validateattributes(N,{'numeric'},{'scalar','integer','positive'});

    h = (b-a)/N;
    x = linspace(a,b,N+1);
    y = f(x);

    if any(~isfinite(y))
        error('Integrand returned non-finite values.');
    end

    I = h*(0.5*y(1)+sum(y(2:end-1))+0.5*y(end));

end

function I = simpson13(f,a,b,N)

    validateattributes(N,{'numeric'},{'scalar','integer','positive'});

    if mod(N,2) ~= 0
        error('Simpson 1/3 rule requires an even number of subintervals.');
    end

    h = (b-a)/N;
    x = linspace(a,b,N+1);
    y = f(x);

    if any(~isfinite(y))
        error('Integrand returned non-finite values.');
    end

    I = h/3*(y(1)+y(end) ...
        +4*sum(y(2:2:end-1)) ...
        +2*sum(y(3:2:end-2)));

end

function [t,y] = euler_method(f,t0,tf,y0,N)

    validateattributes(N,{'numeric'},{'scalar','integer','positive'});

    h = (tf-t0)/N;
    t = linspace(t0,tf,N+1);

    y = zeros(size(t));
    y(1) = y0;

    for n = 1:N
        y(n+1) = y(n)+h*f(t(n),y(n));
    end

end

function [t,y] = heun_method(f,t0,tf,y0,N)

    validateattributes(N,{'numeric'},{'scalar','integer','positive'});

    h = (tf-t0)/N;
    t = linspace(t0,tf,N+1);

    y = zeros(size(t));
    y(1) = y0;

    for n = 1:N

        k1 = f(t(n),y(n));

        predictor = y(n)+h*k1;

        k2 = f(t(n+1),predictor);

        y(n+1) = y(n)+(h/2)*(k1+k2);

    end

end

function [t,y] = rk4_method(f,t0,tf,y0,N)

    validateattributes(N,{'numeric'},{'scalar','integer','positive'});

    h = (tf-t0)/N;
    t = linspace(t0,tf,N+1);

    y = zeros(size(t));
    y(1) = y0;

    for n = 1:N

        k1 = f(t(n),y(n));

        k2 = f(t(n)+h/2,y(n)+h*k1/2);

        k3 = f(t(n)+h/2,y(n)+h*k2/2);

        k4 = f(t(n)+h,y(n)+h*k3);

        y(n+1) = y(n)+(h/6)*(k1+2*k2+2*k3+k4);

    end

end
