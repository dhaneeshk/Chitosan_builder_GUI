[labels, coords] = load_xyz_with_labels('240822_14-45-11_SPM_fit.xyz');

addpath(genpath('G:\My Drive\Research\MatLab Procedures'));
cm = load('G:\My Drive\Research\MatLab Procedures\Dhaneesh Scripts\STM Image Analysis\Colourmaps\Colourmaps.mat');
Colours = cm.Colours;
Julio_color = Colours.Julio;

bonds = [

% --- Glycan 6 ---
glycan(6).C1 glycan(6).C2;
glycan(6).C2 glycan(6).C3;
glycan(6).C3 glycan(6).C4;
glycan(6).C4 glycan(6).C5;
glycan(6).C5 glycan(6).C6;

glycan(6).C1 glycan(6).O1;
glycan(6).C1 glycan(6).O5;
glycan(6).C2 glycan(6).O2;
glycan(6).C3 glycan(6).O3;
glycan(6).C4 glycan(6).O4;
glycan(6).C5 glycan(6).O5;
glycan(6).C6 glycan(6).O6;

% --- Glycan 5 ---
glycan(5).C1 glycan(5).C2;
glycan(5).C2 glycan(5).C3;
glycan(5).C3 glycan(5).C4;
glycan(5).C4 glycan(5).C5;
glycan(5).C5 glycan(5).C6;

glycan(5).C1 glycan(5).O1;
glycan(5).C1 glycan(5).O5;
glycan(5).C2 glycan(5).O2;
glycan(5).C3 glycan(5).O3;
glycan(5).C4 glycan(5).O4;
glycan(5).C5 glycan(5).O5;
glycan(5).C6 glycan(6).O1;

% --- Glycan 4 ---
glycan(4).C1 glycan(4).C2;
glycan(4).C2 glycan(4).C3;
glycan(4).C3 glycan(4).C4;
glycan(4).C4 glycan(4).C5;
glycan(4).C5 glycan(4).C6;

glycan(4).C1 glycan(4).O1;
glycan(4).C1 glycan(4).O5;
glycan(4).C2 glycan(4).O2;
glycan(4).C3 glycan(4).O3;
glycan(4).C4 glycan(4).O4;
glycan(4).C5 glycan(4).O5;
glycan(4).C6 glycan(5).O1;

% --- Glycan 3 ---
glycan(3).C1 glycan(3).C2;
glycan(3).C2 glycan(3).C3;
glycan(3).C3 glycan(3).C4;
glycan(3).C4 glycan(3).C5;
glycan(3).C5 glycan(3).C6;

glycan(3).C1 glycan(3).O1;
glycan(3).C1 glycan(3).O5;
glycan(3).C2 glycan(3).O2;
glycan(3).C3 glycan(3).O3;
glycan(3).C4 glycan(3).O4;
glycan(3).C5 glycan(3).O5;
glycan(3).C6 glycan(4).O1;

% --- Glycan 2 ---
glycan(2).C1 glycan(2).C2;
glycan(2).C2 glycan(2).C3;
glycan(2).C3 glycan(2).C4;
glycan(2).C4 glycan(2).C5;
glycan(2).C5 glycan(2).C6;

glycan(2).C1 glycan(2).O1;
glycan(2).C1 glycan(2).O5;
glycan(2).C2 glycan(2).O2;
glycan(2).C3 glycan(2).O3;
glycan(2).C4 glycan(2).O4;
glycan(2).C5 glycan(2).O5;
glycan(2).C6 glycan(3).O1;

% --- Glycan 1 ---
glycan(1).C1 glycan(1).C2;
glycan(1).C2 glycan(1).C3;
glycan(1).C3 glycan(1).C4;
glycan(1).C4 glycan(1).C5;
glycan(1).C5 glycan(1).C6;

glycan(1).C1 glycan(1).O1;
glycan(1).C1 glycan(1).O5;
glycan(1).C2 glycan(1).O2;
glycan(1).C3 glycan(1).O3;
glycan(1).C4 glycan(1).O4;
glycan(1).C5 glycan(1).O5;
glycan(1).C6 glycan(2).O1;

glycan(7).C1 glycan(1).O1;
glycan(7).C1 glycan(7).C2;
glycan(7).C2 glycan(7).C3;
glycan(7).C3 glycan(7).C4;
glycan(7).C4 glycan(7).C5;
glycan(7).C5 glycan(7).N ;
];

close all
z = coords(:,3);

% ignore hydrogens for surface contact
is_heavy = ~strcmp(labels,'H');

z_min = min(coords(:,3));

% Atom weights (simple choice)
atom_weights = zeros(size(labels));
for i = 1:length(labels)
    switch labels{i}
        case 'H'
            atom_weights(i) = 0.01;
        case 'C'
            atom_weights(i) = 0.05;
        case 'O'
            atom_weights(i) = 2;
        case 'N'
            atom_weights(i) = 1;
        otherwise
            atom_weights(i) = 1.0;
    end
end

sigma = 2;
kappa = 0.01;
I0 = 100;

Nx = 300;
Ny = 300;


pad = 5;  % Å padding
xg = linspace(min(coords(:,1))-pad, max(coords(:,1))+pad, Nx);
yg = linspace(min(coords(:,2))-pad, max(coords(:,2))+pad, Ny);
[X,Y] = meshgrid(xg,yg);


Z_tip = ones(size(X))*max(coords(:,3)); 



for ix = 1:Nx
    for iy = 1:Ny
        dx2 = (X(ix,iy)-coords(:,1)).^2;
        dy2 = (Y(ix,iy)-coords(:,2)).^2;
        lateral = exp(-(dx2 + dy2)/(2*sigma^2));
        

        % Solve for tip height
        z_tip = max(coords(:,3)) + 1;  
        for iter = 1:20
            sum_rho = sum(atom_weights .* lateral .* exp(kappa*(z_tip - coords(:,3))));
            z_tip = z_tip + 0.5*(I0 - sum_rho)/sum_rho;  % small Newton step
        end

        Z_tip(ix,iy) = z_tip;
    end
end

Z_tip_plot = max(Z_tip(:)) - Z_tip;   % flip the contrast

figure
Z = zeros(size(X));
surf(X, Y, Z, Z_tip_plot,...
            'EdgeColor','none',...
            'FaceColor','texturemap');
axis equal tight
% set(gca,'YDir','normal')
colormap(Julio_color)
% colorbar
title('Simulated STM image')

atom_colors = zeros(length(labels),3);
atom_sizes  = zeros(length(labels),1);

for e = 1:length(labels)
    switch labels{e}
        case 'C'
            atom_colors(e,:) = [.2 .2 .2]; 
            atom_sizes(e)   = 60;
        case 'O'
            atom_colors(e,:) = [1 0 0];    
            atom_sizes(e)   = 50;
        case 'H'
            atom_colors(e,:) = [.75 .75 .75]; 
            atom_sizes(e)   = 30;
        case 'N'
            atom_colors(e,:) = [0 0 1];    
            atom_sizes(e)   = 70;
    end
end

hold on
scatter3(coords(:,1), coords(:,2), coords(:,3), ...
            atom_sizes(:), atom_colors, ...
            'filled', ...
            'MarkerEdgeColor','k', ...
            'LineWidth',0.5);
view(2)

X = [coords(bonds(:,1),1) coords(bonds(:,2),1)]';
Y = [coords(bonds(:,1),2) coords(bonds(:,2),2)]';
Z = [coords(bonds(:,1),3) coords(bonds(:,2),3)]';

% Add NaNs to separate line segments
X = [X; nan(1,size(X,2))];
Y = [Y; nan(1,size(Y,2))];
Z = [Z; nan(1,size(Z,2))];


plot3(X(:), Y(:), Z(:), 'k-', 'LineWidth', 1);

