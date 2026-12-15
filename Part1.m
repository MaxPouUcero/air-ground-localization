% Author: Victor Turpin Aguayo
% ASEN 5044 - 11/19/2026 - Part I
% Last edited on 11/28/2026

%% 2

% Nominal Operating Point Linearization
A0 = A_fun(x0_bar);
B0 = B_fun(x0_bar);
C0 = H_fun(x0_bar);

% DT conversion
F0 = expm(A0*Dt);

A_hat0 = [A0 B0; zeros(4 ,10)];
temp = expm(A_hat0*Dt);
G0 = temp(1:6 ,7: end);

H0 = C0;

%% Non -Linear Simulations

% Non -Linear EOMs
f_nl = @(x) [u_bar(1)*cos(x(3)); u_bar(1)*sin(x(3)); u_bar(1)*tan(u_bar(2))/L
             u_bar(3)*cos(x(6)); u_bar(3)*sin(x(6)); u_bar(4)];
% Non -Linear nominal trajectory
[t_nom , x_nom] = ode45(@(t,x) f_nl(x), 0:Dt:100, x0_bar);
x_nom = x_nom';
% Non -Linear disturbed trajectory
[t_nl , x_nl] = ode45(@(t,x) f_nl(x), 0:Dt:100, x0_bar + dx0);
x_nl = x_nl';

% Non -Linear output
y_nl = zeros(5, length(t_nl));
for i = 1: length(t_nl)
    y_nl(:,i) = measurement(x_nl(:,i));
end

% Angle wrapping between [-pi , pi]
x_nl([3 ,6] ,:) = wrapAngle(x_nl([3 ,6] ,:));
y_nl([1 ,3] ,:) = wrapAngle(y_nl([1 ,3] ,:));

%% Linear Simulations

dx_lin = zeros(6,nTime);
dx_lin(: ,1) = dx0;
% Linear disturbance sim loop - Call matrices and update every iteration
for k = 1: length(0:Dt :100) -1
    Ak = A_fun(x_nom(:,k));
    Bk = B_fun(x_nom(:,k));
    Ahat = [Ak , Bk; zeros(4 ,10)];
    temp = expm(Ahat*Dt);
    F = temp(1:6 ,1:6);
    G = temp(1:6 ,7:10);
    du = zeros(4,1);
    dx_lin(:,k+1) = F*dx_lin(:,k) + G*du;
end
% Full linear trajectory
x_lin = dx_lin + x_nom;
% Angle wrapping between [-pi , pi]
x_lin([3 ,6] ,:) = wrapAngle(x_lin([3 ,6] ,:));

% Linear measurement - Note: C(x) = H(x)
y_lin = zeros(5, length(t));
for i = 1: length(t)
    y_lin(:,i) = measurement(x_nom(:,i)) + H_fun(x_nom(:,i)) * dx_lin(:,i);
end
% Angle wrapping between [-pi , pi]
y_lin([1 ,3] ,:) = wrapAngle(y_lin([1 ,3] ,:));
