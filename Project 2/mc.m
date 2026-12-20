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
layer(1) = struct('name','Skin',   'd',1.0, 'mua',0.10,'mus',10.0,'g',0.90,'n',1.40);
layer(2) = struct('name','Fat',    'd',3.0, 'mua',0.05,'mus', 8.0,'g',0.85,'n',1.44);
layer(3) = struct('name','Gland',  'd',5.0, 'mua',0.08,'mus',12.0,'g',0.90,'n',1.40);

zBoundary = [0, cumsum([layer.d])];  % [0, 1, 4, 9] mm
Nphotons = 200;                       % increase to 1e4+ for statistics
maxSteps = 3000;

figure('Color','w'); hold on; box on;

%% Draw layer boundaries
xlim([-4 4]); ylim([0 zBoundary(end)]);
set(gca,'YDir','reverse');
xlabel('x (mm)'); ylabel('Depth z (mm)');
title(sprintf('%d Monte Carlo photon trajectories',Nphotons));

for k = 1:numel(layer)
    yline(zBoundary(k),'k--','LineWidth',1);
    text(3.1,(zBoundary(k)+zBoundary(k+1))/2,layer(k).name, ...
        'HorizontalAlignment','center');
end
yline(zBoundary(end),'k--','LineWidth',1);

%% Photon simulation
for p = 1:Nphotons
    % Initial position and direction: downward pencil beam
    r = [0 0 0];                 % [x y z]
    u = [0 0 1];                 % unit direction vector
    currentLayer = 1;
    w = 1.0;                     % photon weight
    xz = r([1 3]);               % store x-z trajectory

    for step = 1:maxSteps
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
        if sb > 0 && sb < s
            r = r + sb*u;
            xz(end+1,:) = r([1 3]);

            % For this classroom code, assume matched interfaces:
            % no Fresnel reflection/refraction. Just enter next layer.
            if nextLayer < 1 || nextLayer > numel(layer)
                break; % escaped
            end
            currentLayer = nextLayer;
            continue
        end

        % Move to interaction point
        r = r + s*u;
        xz(end+1,:) = r([1 3]);

        % Absorption: deposit a fraction of photon weight
        absorbed = w*(mua/mut);
        w = w - absorbed;

        % Scatter using Henyey-Greenstein phase function
        u = scatterHG(u,layer(currentLayer).g);

        % Russian roulette for low-weight photons
        if w < 1e-4
            if rand < 0.1
                w = w/0.1;
            else
                break
            end
        end
    end

    % Plot this photon's x-z path
    plot(xz(:,1),xz(:,2),'LineWidth',0.5);
end

%% Plot source
plot(0,0,'ko','MarkerFaceColor','k','MarkerSize',5);
text(0.15,0.25,'Photon source');

axis tight
xlim([-4 4]);
ylim([0 zBoundary(end)]);
set(gca,'YDir','reverse');
grid on;

%% ---------- Local function ----------
function uNew = scatterHG(u,g)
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
end




%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
