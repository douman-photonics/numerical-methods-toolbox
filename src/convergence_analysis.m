    
%% CONVERGENCE ANALYSIS
% Numerical Methods Toolbox
% Analysis of Euler, Heun and RK4 methods

clear;
clc;
close all;

f = @(t,y) -2*y;
y_exact = exp(-4);

N_values = [10 20 40 80 160 320];

errors = zeros(length(N_values),3);

for j = 1:length(N_values)

    N = N_values(j);

    [t1,y1] = euler_solver(f,0,2,1,N);
    [t2,y2] = heun_solver(f,0,2,1,N);
    [t3,y3] = rk4_solver(f,0,2,1,N);

    errors(j,1) = abs(y1(end)-y_exact);
    errors(j,2) = abs(y2(end)-y_exact);
    errors(j,3) = abs(y3(end)-y_exact);

end

% Calculate observed convergence orders
orders = zeros(length(N_values)-1,3);

for j = 1:length(N_values)-1
    orders(j,:) = log(errors(j,:)./errors(j+1,:))/log(2);
end

fprintf('\nConvergence Analysis\n');
fprintf('-----------------------------------------------\n');
fprintf('N       Euler         Heun          RK4\n');

for j = 1:length(N_values)
    fprintf('%-5d   %.3e   %.3e   %.3e\n',...
        N_values(j),errors(j,1),errors(j,2),errors(j,3));
end

fprintf('\nObserved convergence orders:\n');
disp(orders);

figure('Color','w');

loglog(N_values,errors(:,1),'o-','LineWidth',1.8);
hold on;
loglog(N_values,errors(:,2),'s-','LineWidth',1.8);
loglog(N_values,errors(:,3),'^-','LineWidth',1.8);

xlabel('Number of steps (N)');
ylabel('Absolute error');
title('Convergence Analysis of ODE Solvers');

legend('Euler','Heun','RK4','Location','best');
grid on;

%% LOCAL FUNCTIONS

function [t,y] = euler_solver(f,t0,tf,y0,N)

    h = (tf-t0)/N;
    t = linspace(t0,tf,N+1);
    y = zeros(size(t));
    y(1) = y0;

    for k = 1:N
        y(k+1) = y(k)+h*f(t(k),y(k));
    end

end

function [t,y] = heun_solver(f,t0,tf,y0,N)

    h = (tf-t0)/N;
    t = linspace(t0,tf,N+1);
    y = zeros(size(t));
    y(1) = y0;

    for k = 1:N

        k1 = f(t(k),y(k));
        yp = y(k)+h*k1;
        k2 = f(t(k+1),yp);

        y(k+1) = y(k)+h*(k1+k2)/2;

    end

end

function [t,y] = rk4_solver(f,t0,tf,y0,N)

    h = (tf-t0)/N;
    t = linspace(t0,tf,N+1);
    y = zeros(size(t));
    y(1) = y0;

    for k = 1:N

        k1 = f(t(k),y(k));
        k2 = f(t(k)+h/2,y(k)+h*k1/2);
        k3 = f(t(k)+h/2,y(k)+h*k2/2);
        k4 = f(t(k)+h,y(k)+h*k3);

        y(k+1) = y(k)+h*(k1+2*k2+2*k3+k4)/6;

    end

end
