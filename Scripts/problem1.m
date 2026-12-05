
clear;
clc;
close all;

scriptDir = fileparts(mfilename('fullpath'));
outDir = fullfile(scriptDir, '..', 'Graphics');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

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


%% 4. Backward Euler matrix

A = speye(N*N) - dt*epsilon^2*L;

Adec = decomposition(A,'chol');


%% 5. Allocate storage

mass = zeros(Nt+1,1);
mass(1) = h^2*sum(U);

snapshotTimes = [0 5 10 20 35 50];

snapshotSteps = round(snapshotTimes/dt);

snapshots = zeros(N,N,length(snapshotTimes));

snapshots(:,:,1) = reshape(U,N,N);

a = exp(-2*dt);
b = 1-a;


%% 6. Operator splitting time integration

tic;

for n = 1:Nt

    Ustar = Adec\U;


    U = Ustar ./ sqrt(a + b*Ustar.^2);


    mass(n+1) = h^2*sum(U);


    k = find(snapshotSteps == n);

    if ~isempty(k)
        snapshots(:,:,k) = reshape(U,N,N);
    end

end

elapsedTime = toc;


%% 7. Final phase field and total mass
% Style follows the MATH550 textbook, "How to Visually Communicate":
%   - signed phase field -> diverging colormap (cmocean 'curl' style,
%     blue-white-red, accessible in protanopia and grayscale)
%   - large LaTeX (Latin Modern) fonts matching the document body
%   - white background, black axes, LaTeX tick labels
%   - reference line in black, labeled directly on the plot

fs = 28;  % font size variable used throughout

% Book palette (contrast-safe under protanopia and grayscale)
teal = [ 67 179 174]/255;  % data line

fig = figure( ...
    "Theme", "light", ...               % plot light even in dark mode
    'Color','w', ...                    % white background
    'Position',[100 100 1300 550]);

tiledlayout(1,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');


% Final phase field
nexttile;

imagesc(x,y,reshape(U,N,N));

set(gca,'YDir','normal');

axis image;
xlim([0 1]);
ylim([0 1]);

colormap(gca, curlMap(256));
cb = colorbar('TickLabelInterpreter','latex', 'FontSize', fs);
clim([-1 1]);
ylabel(cb, '$\phi$', 'Interpreter','latex', 'FontSize', fs);

xlabel('$x$','Interpreter','latex', 'FontSize', fs);
ylabel('$y$','Interpreter','latex', 'FontSize', fs);

title(sprintf('$t = %.0f$',tfinal), ...
    'Interpreter','latex', 'FontSize', fs);

ax = gca;
set(ax, ...
    'LineWidth', 3, ...                 % axes line width
    'FontSize', fs, ...
    'TickLabelInterpreter', 'latex', ...
    'XColor', 'k', ...
    'YColor', 'k', ...
    'Color', 'w', ...                   % white axes background
    'Layer', 'top');


% Total mass versus time
nexttile;

plot(t,mass, ...
    'Color', teal, ...
    'LineWidth', 2.5);

hold on;

% Reference: initial mass -> plain black dashed, excluded from the legend
yline(mass(1),'--', ...
    'Color', 'black', ...
    'LineWidth', 2, ...
    'HandleVisibility', 'off');

% Label the reference directly on the plot, offset away from the line
massRange = max(mass) - min(mass);
if massRange == 0
    massRange = max(abs(mass(1)), 1);
end
labelOffset = 0.1*massRange*sign(mass(end)-mass(1));
if labelOffset == 0
    labelOffset = -0.1*massRange;
end
text(0.05*tfinal, mass(1) + labelOffset, 'initial mass', ...
    'Interpreter', 'latex', ...
    'FontSize', 0.75*fs, ...
    'HorizontalAlignment', 'left');

hold off;

xlabel('$t$','Interpreter','latex', 'FontSize', fs);

ylabel('$\int_\Omega \phi(x,y,t)\,dx\,dy$', ...
    'Interpreter','latex', 'FontSize', fs);

title('Total mass', ...
    'Interpreter','latex', 'FontSize', fs);

grid on;
box on;

xlim([0 tfinal]);

ax = gca;
set(ax, ...
    'LineWidth', 3, ...
    'FontSize', fs, ...
    'TickLabelInterpreter', 'latex', ...
    'XColor', 'k', ...
    'YColor', 'k', ...
    'Color', 'w', ...
    'Layer', 'top');

drawnow; exportgraphics(fig, fullfile(outDir,'problem1_final_and_mass.pdf'), ...
    'Resolution', 300);


%% 8. Snapshots of phase separation
% Same conventions: diverging 'curl'-style colormap for the signed phase
% field, smaller fonts for the multi-panel grid (book convention).

fs2 = 0.8*fs;  % shrink fonts for the panel grid

fig = figure( ...
    "Theme", "light", ...
    'Color','w', ...
    'Position',[100 100 1300 850]);

tiledlayout(2,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for k = 1:length(snapshotTimes)

    nexttile;

    imagesc(x,y,snapshots(:,:,k));

    set(gca,'YDir','normal');

    axis image;
    xlim([0 1]);
    ylim([0 1]);

    colormap(gca, curlMap(256));
    clim([-1 1]);

    xlabel('$x$','Interpreter','latex', 'FontSize', fs2);
    ylabel('$y$','Interpreter','latex', 'FontSize', fs2);

    title(sprintf('$t = %.0f$', ...
        snapshotSteps(k)*dt), ...
        'Interpreter','latex', 'FontSize', fs2);

    ax = gca;
    set(ax, ...
        'LineWidth', 2, ...
        'FontSize', fs2, ...
        'TickLabelInterpreter', 'latex', ...
        'XColor', 'k', ...
        'YColor', 'k', ...
        'Color', 'w', ...
        'Layer', 'top');

end

cb = colorbar('TickLabelInterpreter','latex', 'FontSize', fs2);
cb.Layout.Tile = 'east';
ylabel(cb, '$\phi$', 'Interpreter','latex', 'FontSize', fs2);

sgtitle('Evolution of the Allen-Cahn equation', ...
    'Interpreter','latex', 'FontSize', fs);

drawnow; exportgraphics(fig, fullfile(outDir,'problem1_snapshots.pdf'), ...
    'Resolution', 300);


%% 9. Numerical diagnostics

fprintf('\nAllen-Cahn simulation\n');
fprintf('-----------------------------\n');

fprintf('Grid size:          %d x %d\n',N,N);
fprintf('Grid spacing:       %.6f\n',h);
fprintf('Epsilon:            %.6f\n',epsilon);
fprintf('Time step:          %.6f\n',dt);
fprintf('Number of steps:    %d\n',Nt);

fprintf('Initial mass:       %.8e\n',mass(1));
fprintf('Final mass:         %.8e\n',mass(end));
fprintf('Change in mass:     %.8e\n',mass(end)-mass(1));

fprintf('Minimum phi:        %.8f\n',min(U));
fprintf('Maximum phi:        %.8f\n',max(U));

fprintf('Elapsed time:       %.3f seconds\n',elapsedTime);

fprintf('Laplacian check:    %.8e\n', ...
    norm(L*ones(N*N,1),inf));

%% Local colormap helper
% Self-contained approximation of the cmocean 'curl' diverging map
% recommended by the textbook. If the cmap repository
% (https://github.com/callumroll/cmap) is on the MATLAB path, replace
% curlMap(256) with curl(256).

function map = curlMap(n)
% Diverging map: deep blue <-> white <-> deep red (cmocean 'curl'-style)
A = [0.020 0.135 0.522;    % deep blue
     0.314 0.549 0.784;    % light blue
     0.898 0.933 0.953;    % near white (center)
     0.937 0.702 0.541;    % light orange
     0.686 0.051 0.110];   % deep red
x  = linspace(0, 1, size(A,1));
map = interp1(x, A, linspace(0, 1, n));
end
