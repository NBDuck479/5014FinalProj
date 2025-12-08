%% 5014 Final Project Main Script 

%% Setup Constants 
mu = 398600; 

%% Initial Conditions
r0 = 6678; %km 
theta0 = 0; %deg 
rDot0 = 0; 
thetaDot0 = sqrt(mu/rDot0^3); 

%% Linearized Dynamics
A = [0 1 0 0; 3*mu/r0^3 0 0 2*sqrt(mu/r0); 0 0 0 1; 0 -2*sqrt(mu/r0^5) 0 0]; 

B = [0 0; 1 0; 0 0; 0 1/r0]; 

C = [1 0 0 0; 0 0 1 0]; 

D = [0 0; 0 0]; 


%% PART A 

% 1. It's just writting on the report 

% 2. Deinfe control objectives 

% 3. Determine reachability and observability 

% Controllability matrix 
P = ctrb(A,B); 

% Full rank so fully controllable/reachable! 
rank(P)

% Observability 
O = obsv(A, C); 

rank(O)



%% PArt 5 Luenberger Observer 

% Choose places to put the poles of the system 
des_place = [-.05, -.07, -.08, -.09]; 

% Compute Luenberger gain from this 
L = place(A', C', des_place)'; 

% Choose observer poles (continuous-time)
poles = [-0.5  -0.6  -0.7  -0.8];
L = place(A', C', poles)';

disp('Observer gain L ='); disp(L);

% Nonlinear plant dynamics
f = @(x,u) [...
    x(2);
    x(1)*x(4)^2 - mu/x(1)^2 + u(1);
    x(4);
    -2*x(4)*x(2)/x(1) + (u(2)/x(1)) ];

% Measurement function
h = @(x) [ x(1); x(3) ];

% Initial Conditions
x0 = [ r0;   % r (km)
       0;   % dr/dt (km/s)
       0;    % theta (rad)
       thetaDot0 ]; % dtheta/dt

xhat0 = [ r0; 0; 0; thetaDot0 ];   % observer initial guess

% Simulation
tspan = [0 3600];  % 1 hour
u = [0;0];         % NO control thrust

% Combined system: z = [x; xhat]
odefun = @(t,z) observer_ode(t,z,f,h,L,u);

% simulate
[t,z] = ode45(odefun, tspan, [x0; xhat0]);

% extract trajectories
x     = z(:,1:4);
x_hat = z(:,5:8);
err   = x - x_hat;

% Plots
figure;
subplot(4,1,1); plot(t,x(:,1),'k',t,x_hat(:,1),'r--','LineWidth',1.4);
ylabel('r (km)'); legend('true','est'); grid on;

subplot(4,1,2); plot(t,x(:,2),'k',t,x_hat(:,2),'r--','LineWidth',1.4);
ylabel('r-dot'); legend('true','est'); grid on;

subplot(4,1,3); plot(t,x(:,3),'k',t,x_hat(:,3),'r--','LineWidth',1.4);
ylabel('\theta'); legend('true','est'); grid on;

subplot(4,1,4); plot(t,x(:,4),'k',t,x_hat(:,4),'r--','LineWidth',1.4);
ylabel('\theta-dot'); xlabel('time (s)'); legend('true','est'); grid on;

figure;
plot(t,err,'LineWidth',1.4);
xlabel('time (s)'); ylabel('estimation error');
legend('r','rdot','theta','thetadot');
grid on; title('Observer Estimation Error (Noise-Free)');

% === Nested ODE ===
function dz = observer_ode(t,z,f,h,L,u)
    x    = z(1:4);
    xhat = z(5:8);

    y = h(x);           
    dx = f(x,u);        % plant
    dxhat = f(xhat,u) + L*(y - h(xhat));   % observer

    dz = [dx; dxhat];
end