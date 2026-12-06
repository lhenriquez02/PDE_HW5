
clear;
clc;
close all;

%% 1. Parameters

N = 100;

h = 1/N;
epsilon = h;

tfinal = 50;
dt = h;

Nt = ceil(tfinal/dt);
dt = tfinal/Nt;

t = (0:Nt)*dt;

x = ((1:N)-0.5)*h;
y = ((1:N)-0.5)*h;


%% 2. Construct the finite difference Laplacian

e = ones(N,1);

D = spdiags([e -2*e e],[-1 0 1],N,N);

D(1,1) = -1;
D(N,N) = -1;

D = D/h^2;

I = speye(N);

L = kron(I,D) + kron(D,I);


%% 3. Initial condition

rng(0);

U = epsilon*randn(N*N,1);
U = U - mean(U);

U0 = U;

S0 = sum(U0);
M0 = h^2*S0;


%% 4. Backward Euler matrix

A = speye(N*N) - dt*epsilon^2*L;

Adec = decomposition(A,'chol');

a = exp(-2*dt);
b = 1-a;


%% 5. Allocate storage

mass = zeros(Nt+1,1);
mass(1) = M0;

beta = zeros(Nt,1);


%% 6. Animation parameters

% Save the animation next to the script, regardless of where MATLAB runs
scriptDir = fileparts(mfilename('fullpath'));

filename = fullfile(scriptDir, 'animation.gif');

% Time between saved simulation frames
frameInterval = 0.25;

frameEvery = max(1,round(frameInterval/dt));

% Playback delay between GIF frames
delayTime = 0.05;

% Set to false to remove the interface contour
showInterface = true;

% Remove an existing GIF before writing a new one
if isfile(filename)
    delete(filename);
end


%% 7. Initialize figure

fig = figure('Color','w', ...
    'Position',[100 100 1050 500], ...
    'Resize','off');

tiledlayout(1,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');


% -----------------------------------------
% Left panel: phase field
% -----------------------------------------

ax1 = nexttile;

Phi = reshape(U,N,N);

im = imagesc(ax1,x,y,Phi);

set(ax1,'YDir','normal');

axis(ax1,'image');

xlim(ax1,[0 1]);
ylim(ax1,[0 1]);

clim(ax1,[-1 1]);

% Blue-white-red diverging colormap
c = linspace(0,1,128)';

blueWhite = [c c ones(128,1)];
whiteRed = [ones(128,1) flipud(c) flipud(c)];

cmap = [blueWhite; whiteRed];

colormap(ax1,cmap);

cb = colorbar(ax1);
cb.Label.String = '\phi';

xlabel(ax1,'$x$','Interpreter','latex');
ylabel(ax1,'$y$','Interpreter','latex');

title(ax1,'$t = 0$','Interpreter','latex');

set(ax1,'FontSize',13,'LineWidth',1.2);

hold(ax1,'on');

% Initialize interface contour
if showInterface

    [~,interface] = contour(ax1,x,y,Phi, ...
        [0 0],'k','LineWidth',0.6);

end


% -----------------------------------------
% Right panel: total mass
% -----------------------------------------

ax2 = nexttile;

massLine = plot(ax2,0,M0, ...
    'Color',[0 0.4470 0.6980], ...
    'LineWidth',1.8);

hold(ax2,'on');

yline(ax2,M0,'--k','Initial mass');

xlabel(ax2,'$t$','Interpreter','latex');

ylabel(ax2, ...
    '$\int_\Omega \phi(x,y,t)\,dx\,dy$', ...
    'Interpreter','latex');

title(ax2,'Total mass');

xlim(ax2,[0 tfinal]);

% Fixed limits to avoid rescaling every frame
ylim(ax2,M0 + [-1e-14 1e-14]);

grid(ax2,'on');
box(ax2,'on');

set(ax2,'FontSize',13,'LineWidth',1.2);

sgtitle('Conservative Allen-Cahn equation', ...
    'FontSize',16);


%% 8. Save the initial GIF frame

drawnow;

frame = getframe(fig);

rgb = frame2im(frame);

[imind,cm] = rgb2ind(rgb,256);

imwrite(imind,cm,filename,'gif', ...
    'LoopCount',Inf, ...
    'DelayTime',delayTime);


%% 9. Conservative operator splitting

tic;

for n = 1:Nt

    Ustar = Adec\U;


    Ustarstar = Ustar ./ sqrt(a + b*Ustar.^2);


    sqrtF = 0.5*abs(Ustarstar.^2 - 1);

    denominator = sum(sqrtF);

    discrepancy = S0 - sum(Ustarstar);

    if denominator > 0

        beta(n) = discrepancy/(dt*denominator);

        U = Ustarstar + dt*beta(n)*sqrtF;

    elseif abs(discrepancy) <= ...
            100*eps*max(1,sum(abs(Ustarstar)))

        beta(n) = 0;

        U = Ustarstar;

    else

        error('Mass correction is undefined.');

    end


    mass(n+1) = h^2*sum(U);


    % -----------------------------------------
    % Update animation and save GIF frame
    % -----------------------------------------

    if mod(n,frameEvery) == 0 || n == Nt

        Phi = reshape(U,N,N);

        % Update phase field
        set(im,'CData',Phi);

        % Update interface contour
        if showInterface

            set(interface,'ZData',Phi);

        end

        % Update time displayed above phase field
        title(ax1,sprintf('$t = %.2f$',t(n+1)), ...
            'Interpreter','latex');

        % Update mass plot
        set(massLine, ...
            'XData',t(1:n+1), ...
            'YData',mass(1:n+1));

        drawnow;

        % Capture current figure
        frame = getframe(fig);

        rgb = frame2im(frame);

        % Convert RGB image to indexed image
        [imind,cm] = rgb2ind(rgb,256);

        % Append frame to GIF
        imwrite(imind,cm,filename,'gif', ...
            'WriteMode','append', ...
            'DelayTime',delayTime);

    end

end

elapsedTime = toc;


%% 10. Numerical diagnostics

fprintf('\nConservative Allen-Cahn animation\n');
fprintf('-------------------------------------\n');

fprintf('Grid size:          %d x %d\n',N,N);
fprintf('Time step:          %.6f\n',dt);
fprintf('Number of steps:    %d\n',Nt);

fprintf('Initial mass:       %.8e\n',M0);
fprintf('Final mass:         %.8e\n',mass(end));

fprintf('Maximum mass error: %.8e\n', ...
    max(abs(mass-M0)));

fprintf('Minimum phi:        %.8f\n',min(U));
fprintf('Maximum phi:        %.8f\n',max(U));

fprintf('Elapsed time:       %.3f seconds\n',elapsedTime);

fprintf('GIF saved to:       %s\n', filename);
