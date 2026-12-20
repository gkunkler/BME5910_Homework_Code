%% Simple 3-layer Monte Carlo photon transport
% Classroom example for Biomedical Optics
% Demonstrates:
%   1) photon launch
%   2) random step length
%   3) absorption
%   4) Henyey-Greenstein scattering
%   5) crossing planar layer boundaries
%   6) 2-D photon trajectories (x-z)
%
% Units: mm, 1/mm
clear; clc; close all;
rng(1);                         % repeatable demonstration

%% Three tissue layers
%                 thickness   mua    mus     g       n
layer(1) = struct('name','Skin',   'd',1.0, 'mua',0.10,'mus',10.0,'g',0.90,'n',1.40); % Default
layer(2) = struct('name','Fat',    'd',3.0, 'mua',0.05,'mus', 8.0,'g',0.85,'n',1.44);
layer(3) = struct('name','Gland',  'd',5.0, 'mua',0.08,'mus',12.0,'g',0.90,'n',1.40);

% layer(1) = struct('name','Fat',   'd',9.0, 'mua',0.10,'mus',10.0,'g',0.99,'n',1.40); % Anisotropy testing (Q3,Q7)

% layer(1) = struct('name','Skin',   'd',1.0, 'mua',0.05,'mus', 20.0,'g',0.90,'n',1.40); % Modify properties (Q4)
% layer(2) = struct('name','Fat',    'd',3.0, 'mua',1.00,'mus', 8.0,'g',0.85,'n',1.44);
% layer(3) = struct('name','Gland',  'd',5.0, 'mua',0.05,'mus', 2.0,'g',0.90,'n',1.40);

% layer(1) = struct('name','n = 1.2',   'd',3.0, 'mua',0,'mus', 5,'g',0.90,'n',1.2); % Fresnel Testing
% layer(2) = struct('name','n = 2',    'd',3.0, 'mua',0,'mus', 5,'g',0.90,'n',2);
% layer(3) = struct('name','n = 1.2',    'd',3.0, 'mua',0,'mus', 5,'g',0.90,'n',1.2);

% Inclusion matches index of refraction and scattering of parent layer
% It is a cylinder in the y-direction
%                                      radius     depth  mua
inclusion = struct('name','Inclusion', 'r', 0.5, 'd',3, 'mua', 10);

zBoundary = [0, cumsum([layer.d])];  % [0, 1, 4, 9] mm
Nlayers = numel(layer);
Nphotons = 200;                       % increase to 1e4+ for statistics
maxSteps = 3000;
num_iterations = 1;
doFresnel = false;
num_energy_bins = 100;
doInclusion = true;

figure('Color','w'); hold on; box on;

%% Photon simulation
terminations_array = zeros(num_iterations, Nlayers+3);
energy_array = zeros(num_iterations, Nlayers+3);
energy_bins = linspace(0,zBoundary(end),num_energy_bins+1);
energy_histogram = zeros(num_energy_bins);
theta_distribution = [];
phi_distribution = [];
for iteration = 1:num_iterations
    termination = zeros(1,Nlayers+3); % First n are layer absorption, then combined absorption, then escape through top and escape through bottom
    energy = zeros(1,Nlayers+3);
    for p = 1:Nphotons
        % Initial position and direction: downward pencil beam
        r = [0 0 0];                 % [x y z]
        u = [0 0 1];                 % unit direction vector
        currentLayer = 1;
        w = 1.0;                     % photon weight
        xz = r([1 3]);               % store x-z trajectory
        xyz = r;                     % store 3D trajectory
        inInclusion = false;         % Track whether photon is currently in inclusion
        enteredInclusion = false;    % Track whether photon enter inclusion
    
        for step = 1:maxSteps

            if abs(norm(u)-1) > 0.001
                error('Direction not normalized')
            end

            mua = layer(currentLayer).mua;
            mus = layer(currentLayer).mus;
            mut = mua + mus;
    
            % Random physical step
            s = -log(rand)/mut;
    
            % Distance to next layer boundary along current direction
            if u(3) > 0
                zNext = zBoundary(currentLayer+1);
                sb = (zNext-r(3))/u(3);
                nextLayer = currentLayer + 1;
            elseif u(3) < 0
                zNext = zBoundary(currentLayer);
                sb = (zNext-r(3))/u(3);
                nextLayer = currentLayer - 1;
            else
                sb = inf; nextLayer = currentLayer;
            end
    
            % If boundary is reached before the interaction:
            if sb >= 0 && sb < s
                r = r + sb*u;
                xz(end+1,:) = r([1 3]);
                xyz(end+1,:) = r;

                % Determine whether photon escapes
                if nextLayer < 1
                    termination(end-1) = termination(end-1) + 1;
                    energy(end-1) = energy(end-1) + w;
                    break; % escaped from the top
                elseif nextLayer > numel(layer)
                    termination(end) = termination(end) + 1;
                    energy(end) = energy(end) + w;
                    break; % escaped from the bottom
                end
                % Add fresnel
                if doFresnel
                    n_1 = layer(currentLayer).n;
                    n_2 = layer(nextLayer).n;
                    [u, reflected] = fresnel(u,n_1,n_2);
                else
                    % If fresnel isn't activated, no reflection possible
                    reflected = false;
                end
                r = r + (s-sb)*mut/(layer(nextLayer).mua+layer(nextLayer).mus)*u;
                xz(end+1,:) = r([1 3]);
                xyz(end+1,:) = r;

                if reflected == false
                    currentLayer = nextLayer;
                end

                continue
            end
    
            % Move to interaction point
            r = r + s*u;
            xz(end+1,:) = r([1 3]);
            xyz(end+1,:) = r;

            % Check whether the photon is in the inclusion
            inInclusion = false;
            if r(1)*r(1) + (r(3)-inclusion.d)*(r(3)-inclusion.d) < inclusion.r*inclusion.r && doInclusion
                mua = inclusion.mua;
                inInclusion = true;
                enteredInclusion = true;
            end
    
            % Absorption: deposit a fraction of photon weight
            absorbed = w*(mua/mut);
            w = w - absorbed;
            energy(currentLayer) = energy(currentLayer) + absorbed;
            energy(end-2) = energy(end-2) + absorbed;
            idx = find(energy_bins >= r(3), 1, 'first');
            energy_histogram(idx) =  energy_histogram(idx) + absorbed;
    
            % Scatter using Henyey-Greenstein phase function
            [u, theta_scatter, phi_scatter] = scatterHG(u,layer(currentLayer).g);
            theta_distribution(end+1) = theta_scatter;
            phi_distribution(end+1) = phi_scatter;
    
            % Russian roulette for low-weight photons
            if w < 1e-4
                if rand < 0.1
                    w = w/0.1;
                else
                    termination(currentLayer) = termination(currentLayer) + 1;
                    energy(currentLayer) = energy(currentLayer) + w;
                    termination(end-2) = termination(end-2) + 1;
                    energy(end-2) = energy(end-2) + w;
                    energy_histogram(idx) =  energy_histogram(idx) + w;
                    break
                end
            end
        end
    
        % Plot this photon's x-z path
        if enteredInclusion
            plot(xz(:,1),xz(:,2),'LineWidth',0.5, 'Color','blue');
        else
            plot(xz(:,1),xz(:,2),'LineWidth',0.5, 'Color','red');
        end
        %plot3(xyz(:,1), xyz(:,2), xyz(:,3), 'LineWidth', 0.5);

    end
    terminations_array(iteration, :) = termination;
    energy_array(iteration,:) = energy;
end

%% Print convergence statistics
terminations_array
mean(terminations_array, 1)' % terminations
std(terminations_array, 1)' % uncertainty of terminations
mean(energy_array,1)' % energy deposition
std(energy_array,1)' % uncertainty of energy deposition

%% Plot source 2D
plot(0,0,'ko','MarkerFaceColor','k','MarkerSize',5);
text(0.15,0.25,'Photon source', 'BackgroundColor','white');

axis tight
axis equal
xlim([-4 4]);
ylim([0 zBoundary(end)]);

set(gca,'YDir','reverse');

grid on;

%% Plot source 3D
% grid on
% axis equal
% xlabel('x (mm)')
% xlim([-4 4]);
% ylabel('y (mm)')
% ylim([-4 4]);
% zlabel('Depth z (mm)')
% zlim([0 zBoundary(end)]);
% set(gca,'ZDir','reverse');
% view(3)

%% Draw labels
xlim([-4 4]); ylim([0 zBoundary(end)]);
set(gca,'YDir','reverse');
xlabel('x (mm)'); ylabel('Depth z (mm)');
title(sprintf('%d Monte Carlo photon trajectories',Nphotons));

for k = 1:numel(layer)
    yline(zBoundary(k),'k--','LineWidth',2);
    text(3.1,(zBoundary(k)+zBoundary(k+1))/2,layer(k).name, ...
        'HorizontalAlignment','center', 'BackgroundColor','white');
end
yline(zBoundary(end),'k--','LineWidth',1);


if doInclusion
    t = linspace(0, 2*pi, 200);
    xInc = inclusion.r * cos(t);
    zInc = inclusion.d + inclusion.r * sin(t);
    plot(xInc, zInc, 'k--', 'LineWidth', 1.5);
end
%% Plot distribution of scatter angles
hold off;
figure(2)
histogram(theta_distribution, 100, 'BinLimits',[0,pi])
xlabel('Theta [rad]')
ylabel('Number of Scatters')

figure(3)
histogram(phi_distribution, 100, 'BinLimits',[0,pi])
xlabel('Phi [rad]')
ylabel('Number of Scatters')

%% Plot energy deposition over z
figure(4)
plot(energy_bins(1:end-1), energy_histogram/sum(energy_histogram)/zBoundary(end))
xlabel('Depth, z [mm]')
ylabel('Normalized Energy Deposition [1/mm]')
xlim([0 zBoundary(end)])

%% ---------- Local function ----------
function [uNew,theta,phi] = scatterHG(u,g)
% Sample scattering angle from the Henyey-Greenstein phase function.

    xi = rand;

    if abs(g) < 1e-12
        cosTheta = 2*xi - 1;
    else
        cosTheta = (1/(2*g)) * ...
            (1 + g^2 - ((1-g^2)/(1-g+2*g*xi))^2);
    end

    cosTheta = max(-1,min(1,cosTheta));
    sinTheta = sqrt(1-cosTheta^2);
    phi = 2*pi*rand;

    % Build two vectors perpendicular to the current direction
    if abs(u(3)) < 0.999
        a = [0 0 1];
    else
        a = [1 0 0];
    end

    e1 = cross(u,a);
    e1 = e1/norm(e1);
    e2 = cross(u,e1);

    % New direction in the local scattering coordinate system
    uNew = cosTheta*u + ...
           sinTheta*cos(phi)*e1 + ...
           sinTheta*sin(phi)*e2;

    uNew = uNew/norm(uNew);
    theta = acos(cosTheta);
end

function [uNew, reflected] = fresnel(u,n_1,n_2)

    theta_1 = acos(u(3));
    phi = acos(min(1,u(1)/sin(theta_1)));
    
    if u(3) < 0 % Flip the angle if the photon is moving up (negative z)
        theta_1 = pi - theta_1;
    end

    TIRcheck = n_1/n_2*sin(theta_1);
    if abs(TIRcheck) > 1 % Check for total internal reflection first
        uNew = [u(1), u(2), -u(3)];
        uNew = uNew/norm(uNorm);
        reflected = true;
        return
    end
    theta_2 = asin(min(1,TIRcheck));

    R_s = ((n_1*cos(theta_1) - n_2*cos(theta_2))/(n_1*cos(theta_1) + n_2*cos(theta_2)))^2;
    R_p = ((n_1*cos(theta_2) - n_2*cos(theta_1))/(n_1*cos(theta_2) + n_2*cos(theta_1)))^2;
    R = (R_s + R_p)/2;

    if rand < R
        % Reflect
        uNew = [u(1), u(2), -u(3)];
        uNew = uNew/norm(uNorm);
        reflected = true;
        return

    else
        % Transmit
        if u(3) < 0 % Flip the angle if the photon is moving up (negative z)
            theta_2 = pi - theta_1;
        end
        uNew = [sin(theta_2)*cos(phi), sin(theta_2)*sin(phi), cos(theta_2)];
        uNew = uNew/norm(uNorm);
        reflected = false;
        return
    end

end