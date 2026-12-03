
clear;clc;close all;
p=params();
if ~exist('results','dir'),mkdir('results');end
N=80;
tol=0.05;
r0=[1500;0;2000];
v0=[-75;0;100];

% Common Case A flags
flagsA=struct('no_subsurface',false,'glide_slope',false,...
    'final_thrust_up',true,'pointing_constraint',false);

%% 1. GLIDE SLOPE SWEEP (CASE C)

% Case B is used as a reference so it has no glide slope
flagsB=flagsA;
flagsB.no_subsurface=true;
[tfB,solB]=tf_search(r0,v0,N,flagsB,p,tol);
fuelB=solB.fuel;

theta=(horzcat((30:10:80),(81:1:90)))';
n=length(theta);
fuel=nan(n,1);
tf=nan(n,1);
feasible=false(n,1);
gap=nan(n,1);

for i=1:n
    flags=flagsA;
    flags.no_subsurface=true;
    flags.glide_slope=true;
    flags.theta_alt_max=deg2rad(theta(i));

    tic;
    [tf(i),sol]=tf_search(r0,v0,N,flags,p,tol);
    if isstruct(sol)&&isfield(sol,'feasible')&&sol.feasible
        feasible(i)=true;
        fuel(i)=sol.fuel;
        gap(i)=sol.slack_gap;
    end
    fprintf('Glide %.0f deg: feasible=%d, fuel=%.3f\n',...
        theta(i),feasible(i),fuel(i));
end

penalty=fuel-fuelB;
G=table(theta,feasible,tf,fuel,penalty,gap);
writetable(G,'results/glide_slope.csv');

% we find the optimal fuel penalty plus the minimum feasible angle
idx=find(feasible&penalty>0.1);
if ~isempty(idx)
    fprintf('\nFuel penalty starts at approximately %.1f deg\n',...
        max(theta(idx)));
else
    fprintf('\nNo measurable fuel penalty detected.\n');
end

idx=find(feasible);
if ~isempty(idx)
    fprintf('Smallest tested feasible angle: %.1f deg\n',min(theta(idx)));
    if min(idx)>1
        fprintf('Previous tested angle was infeasible: %.1f deg\n',...
            theta(min(idx)-1));
    end
end

% Glide slope plots
figure;
subplot(3,1,1);
plot(theta(feasible),fuel(feasible),'bo-');hold on;
yline(fuelB,'r--');
ylabel('Fuel (kg)');title('Glide Slope: Fuel');
grid on;

subplot(3,1,2);
plot(theta(feasible),penalty(feasible),'bo-');
yline(0,'k--');
ylabel('Extra fuel (kg)');title('Fuel Penalty vs Case B');
grid on;

subplot(3,1,3);
stairs(theta,double(feasible),'LineWidth',1.5);
yticks([0 1]);yticklabels({'Infeasible','Feasible'});
xlabel('Glide slope angle (deg)');
title('Feasibility');grid on;

saveas(gcf,'results/glide_slope.png');

% Here, we sweep the minimum throttle on case A

% Change minimum thrust from 10% to 50% of maximum
T1_fraction=(0.1:0.05:0.5)';
n=length(T1_fraction);
fuel=nan(n,1);
tf=nan(n,1);
gap=nan(n,1);
feasible=false(n,1);

for i=1:n
    pi=p;
    pi.T1=T1_fraction(i)*pi.T_bar;
    pi.rho1=pi.n_thrusters*pi.T1*cos(pi.phi);

    tic;
    [tf(i),sol]=tf_search(r0,v0,N,flagsA,pi,tol);

    if isstruct(sol)&&isfield(sol,'feasible')&&sol.feasible
        feasible(i)=true;
        fuel(i)=sol.fuel;
        gap(i)=sol.slack_gap;
    end
    fprintf('Min throttle %.0f%%: feasible=%d, fuel=%.3f\n',...
        100*T1_fraction(i),feasible(i),fuel(i));
end

M=table(T1_fraction,feasible,tf,fuel,gap);
writetable(M,'results/min_throttle.csv');

%We find the Minimum throttle plots
figure;
subplot(2,1,1);
plot(100*T1_fraction(feasible),fuel(feasible),'bo-');
xlabel('Minimum throttle (% of maximum)');
ylabel('Fuel (kg)');
title('Minimum Throttle vs Fuel');
grid on;

subplot(2,1,2);
plot(100*T1_fraction(feasible),gap(feasible),'ro-');
xlabel('Minimum throttle (% of maximum)');
ylabel('Relaxation gap (m/s^2)');
title('Minimum Throttle vs Relaxation Gap');
grid on;

saveas(gcf,'results/min_throttle.png');

% Here we take case A and fix the time tf to 72seconds and sweep the number
% of nodes
Ns=[20;40;80;160;320];
n=length(Ns);
fuel=nan(n,1);
solve_time=nan(n,1);
gap=nan(n,1);
feasible=false(n,1);
for i=1:n
    tic;
    sol=solve_p4(r0,v0,72,Ns(i),flagsA,p);
    solve_time(i)=toc;

    if isstruct(sol)&&isfield(sol,'feasible')&&sol.feasible
        feasible(i)=true;
        fuel(i)=sol.fuel;
        gap(i)=sol.slack_gap;
    end

    fprintf('N=%d: feasible=%d, fuel=%.3f, time=%.2f s\n',...
        Ns(i),feasible(i),fuel(i),solve_time(i));
end

R=table(Ns,feasible,fuel,solve_time,gap);
writetable(R,'results/node_sweep.csv');

% plotting here
figure;
subplot(3,1,1);
plot(Ns(feasible),fuel(feasible),'bo-');
ylabel('Fuel (kg)');
title('Number of Nodes vs Fuel');
grid on;

subplot(3,1,2);
plot(Ns,solve_time,'ro-');
ylabel('Solve time (s)');
title('Number of Nodes vs Solve Time');
grid on;

subplot(3,1,3);
plot(Ns(feasible),gap(feasible),'ko-');
xlabel('Number of nodes N');
ylabel('Relaxation gap (m/s^2)');
title('Number of Nodes vs Relaxation Gap');
grid on;

saveas(gcf,'results/node_sweep.png');


