function glycan_stm_gui 

%% --- Load molecular data ---
stm_base_name = '';
stm_path = '';

[labels, coords0] = load_xyz_with_labels('Unstapled_zigzag_v1.xyz');
coords = coords0;  % working copy

addpath(genpath('G:\My Drive\Research\MatLab Procedures'));
cm = load('G:\My Drive\Research\MatLab Procedures\Dhaneesh Scripts\STM Image Analysis\Colourmaps\Colourmaps.mat');
Colours = cm.Colours;
Julio_color = Colours.Julio;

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

 is_heavy = ~strcmp(labels,'H');

%% Glycan structure
ind_start = 2;

glycan(6).O2 = 3 - ind_start;
glycan(6).O3 = 4 - ind_start;
glycan(6).O4 = 5 - ind_start;
glycan(6).O6 = 6 - ind_start;
glycan(6).O5 = 7 - ind_start;
glycan(6).O1 = 8 - ind_start;

glycan(5).O2 = 9 - ind_start; %glycan(5).O6 is the same as glycan(6).O1
glycan(5).O3 = 10 - ind_start;
glycan(5).O4 = 11 - ind_start;
glycan(5).O5 = 12 - ind_start;
glycan(5).O1 = 13 - ind_start;

glycan(4).O2 = 14 - ind_start;
glycan(4).O3 = 15 - ind_start;
glycan(4).O4 = 16 - ind_start;
glycan(4).O5 = 17 - ind_start;
glycan(4).O1 = 18 - ind_start;

glycan(3).O2 = 19 - ind_start;
glycan(3).O3 = 20 - ind_start;
glycan(3).O4 = 21 - ind_start;
glycan(3).O5 = 22 - ind_start;
glycan(3).O1 = 23 - ind_start;

glycan(2).O2 = 24 - ind_start;
glycan(2).O3 = 25 - ind_start;
glycan(2).O4 = 26 - ind_start;
glycan(2).O5 = 27 - ind_start;
glycan(2).O1 = 28 - ind_start;

glycan(1).O2 = 29 - ind_start;
glycan(1).O3 = 30 - ind_start;
glycan(1).O4 = 31 - ind_start;
glycan(1).O5 = 32 - ind_start;
glycan(1).O1 = 33 - ind_start;

glycan(6).C2 = 35 - ind_start;
glycan(6).C3 = 36 - ind_start;
glycan(6).C4 = 37 - ind_start;
glycan(6).C6 = 38 - ind_start;
glycan(6).C5 = 39 - ind_start;
glycan(6).C1 = 40 - ind_start;

glycan(5).C6 = 41 - ind_start;
glycan(5).C2 = 42 - ind_start;
glycan(5).C3 = 43 - ind_start;
glycan(5).C4 = 44 - ind_start;
glycan(5).C5 = 45 - ind_start;
glycan(5).C1 = 46 - ind_start;

glycan(4).C6 = 47 - ind_start;
glycan(4).C2 = 48 - ind_start;
glycan(4).C3 = 49 - ind_start;
glycan(4).C4 = 50 - ind_start;
glycan(4).C5 = 51 - ind_start;
glycan(4).C1 = 52 - ind_start;

glycan(3).C6 = 53 - ind_start;
glycan(3).C2 = 54 - ind_start;
glycan(3).C3 = 55 - ind_start;
glycan(3).C4 = 56 - ind_start;
glycan(3).C5 = 57 - ind_start;
glycan(3).C1 = 58 - ind_start;

glycan(2).C6 = 59 - ind_start;
glycan(2).C2 = 60 - ind_start;
glycan(2).C3 = 61 - ind_start;
glycan(2).C4 = 62 - ind_start;
glycan(2).C5 = 63 - ind_start;
glycan(2).C1 = 64 - ind_start;

glycan(1).C6 = 65 - ind_start;
glycan(1).C2 = 66 - ind_start;
glycan(1).C3 = 67 - ind_start;
glycan(1).C4 = 68 - ind_start;
glycan(1).C5 = 69 - ind_start;
glycan(1).C1 = 70 - ind_start;

glycan(7).C5 = 71 - ind_start;%actually lipid
glycan(7).C4 = 72 - ind_start;
glycan(7).C3 = 73 - ind_start;
glycan(7).C2 = 74 - ind_start;
glycan(7).C1 = 75 - ind_start;
glycan(7).N = 34 - ind_start;

glycan(6).H1 = 76 - ind_start;
glycan(6).H2 = 77 - ind_start;
glycan(6).H3 = 78 - ind_start;
glycan(6).H4 = 79 - ind_start;
glycan(6).H5 = 80 - ind_start;
glycan(6).H6 = 81 - ind_start;
glycan(6).H7 = 82 - ind_start;
glycan(6).H8 = 83 - ind_start;
glycan(6).H9 = 84 - ind_start;
glycan(6).H10 = 85 - ind_start;
glycan(6).H11 = 148 - ind_start;

glycan(5).H1 = 86 - ind_start;
glycan(5).H2 = 87 - ind_start;
glycan(5).H3 = 88 - ind_start;
glycan(5).H4 = 89 - ind_start;
glycan(5).H5 = 90 - ind_start;
glycan(5).H6 = 91 - ind_start;
glycan(5).H7 = 92 - ind_start;
glycan(5).H8 = 93 - ind_start;
glycan(5).H9 = 94 - ind_start;
glycan(5).H10 = 95 - ind_start;

glycan(4).H1 = 96 - ind_start;
glycan(4).H2 = 97 - ind_start;
glycan(4).H3 = 98 - ind_start;
glycan(4).H4 = 99 - ind_start;
glycan(4).H5 = 100 - ind_start;
glycan(4).H6 = 101 - ind_start;
glycan(4).H7 = 102 - ind_start;
glycan(4).H8 = 103 - ind_start;
glycan(4).H9 = 104 - ind_start;
glycan(4).H10 = 105 - ind_start;

glycan(3).H1 = 106 - ind_start;
glycan(3).H2 = 107 - ind_start;
glycan(3).H3 = 108 - ind_start;
glycan(3).H4 = 109 - ind_start;
glycan(3).H5 = 110 - ind_start;
glycan(3).H6 = 111 - ind_start;
glycan(3).H7 = 112 - ind_start;
glycan(3).H8 = 113 - ind_start;
glycan(3).H9 = 114 - ind_start;
glycan(3).H10 = 115 - ind_start;

glycan(2).H1 = 116 - ind_start;
glycan(2).H2 = 117 - ind_start;
glycan(2).H3 = 118 - ind_start;
glycan(2).H4 = 119 - ind_start;
glycan(2).H5 = 120 - ind_start;
glycan(2).H6 = 121 - ind_start;
glycan(2).H7 = 122 - ind_start;
glycan(2).H8 = 123 - ind_start;
glycan(2).H9 = 124 - ind_start;
glycan(2).H10 = 147 - ind_start;

glycan(1).H1 = 125 - ind_start; 
glycan(1).H2 = 126 - ind_start;
glycan(1).H3 = 127 - ind_start;
glycan(1).H4 = 128 - ind_start;
glycan(1).H5 = 129 - ind_start;
glycan(1).H6 = 130 - ind_start;
glycan(1).H7 = 131 - ind_start;
glycan(1).H8 = 132 - ind_start;
glycan(1).H9 = 133 - ind_start;
glycan(1).H10 = 134 - ind_start;

glycan(7).H1 = 135 - ind_start;
glycan(7).H2 = 136 - ind_start;
glycan(7).H3 = 137 - ind_start;
glycan(7).H4 = 138 - ind_start;
glycan(7).H5 = 139 - ind_start;
glycan(7).H6 = 140 - ind_start;
glycan(7).H7 = 141 - ind_start;
glycan(7).H8 = 142 - ind_start;
glycan(7).H9 = 143- ind_start;
glycan(7).H10 = 144 - ind_start;
glycan(7).H11 = 145- ind_start;
glycan(7).H12 = 146 - ind_start;


%% bonds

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

%% Atomic containers
N_gly = numel(glycan);
all_atoms = struct2cell(glycan);
all_atoms = all_atoms(~cellfun(@isempty, all_atoms));
all_atoms = unique(cell2mat(all_atoms));
all_atoms = all_atoms(is_heavy(all_atoms));

for gl = 1:N_gly
    atoms_g = struct2cell(glycan(gl));
    atoms_g = atoms_g(~cellfun(@isempty, atoms_g));
    atoms_g = unique(cell2mat(atoms_g));
    atoms_g = atoms_g(is_heavy(atoms_g));
    other_atoms = setdiff(all_atoms, atoms_g, 'stable');
    switch gl 
        case 1
            other_atoms(other_atoms == glycan(2).O1) = [];
            other_atoms(other_atoms == glycan(7).C1) = [];
        case 2
            other_atoms(other_atoms == glycan(3).O1) = [];
            other_atoms(other_atoms == glycan(1).C6) = [];
        case 3
            other_atoms(other_atoms == glycan(4).O1) = [];
            other_atoms(other_atoms == glycan(2).C6) = [];
        case 4
            other_atoms(other_atoms == glycan(5).O1) = [];
            other_atoms(other_atoms == glycan(3).C6) = [];
        case 5
            other_atoms(other_atoms == glycan(6).O1) = [];
            other_atoms(other_atoms == glycan(4).C6) = [];
        case 6
            other_atoms(other_atoms == glycan(5).C6) = [];
        case 7
            other_atoms(other_atoms == glycan(1).O1) = [];
    end
    atoms(gl).other = other_atoms;
    atoms(gl).self = atoms_g;
end


%% Create UI

fig = uifigure('Name','Glycan STM Fitter','Position',[100 100 1200 800]);
ax = uiaxes(fig,'Position',[50 250 700 550]);
set(ax, 'Color', 'w');     % axes background
axis(ax,'equal'); hold(ax,'on');
view(ax,2)
grid(ax,'on')

ax.GridColor = [0.7 0.7 0.7];      % light gray
ax.GridAlpha = 0.4;                % transparency

ax.MinorGridColor = [0.85 0.85 0.85];
ax.MinorGridAlpha = 0.25;
ax.MinorGridLineStyle = ':';

ax.XMinorGrid = 'on';
ax.YMinorGrid = 'on';

xlabel(ax,'X')
ylabel(ax,'Y')
zlabel(ax,'Z')

%% buttons and displays

%STM button
uibutton(fig,'Text','Load STM',...
    'Position',[50 175 100 30],...
    'ButtonPushedFcn',@load_stm);

%Save SDF button
uibutton(fig, 'Text','Save SDF', ...
    'Position',[50 225 100 30], ...
    'ButtonPushedFcn', @save_sdf_callback);

%Load SDF button 
uibutton(fig, 'Text', 'Load SDF', ...
    'Position',[200 225 100 30], ...
    'ButtonPushedFcn', @load_sdf);

%Stapled bonds 
staple_length_disp = gobjects(2,1);  % array to hold handles
staple_length_disp(1) = uieditfield(fig,'numeric',...
        'Position',[800 600 80 22],...
        'Value',0,'Editable','off'); % read-only
staple_length_disp(2) = uieditfield(fig,'numeric',...
        'Position',[800 550 80 22],...
        'Value',0,'Editable','off'); % read-only

uilabel(fig,'Text','staple (2,6) length', ...
    'Position',[800 620 120 22]);

uilabel(fig,'Text','staple (2,4) length', ...
    'Position',[800 570 120 22]);

uilabel(fig,'Text','9C staple length =', ...
    'Position',[800 520 100 22]);
uilabel(fig,'Text','13.4 Ang (O to O)', ...
    'Position',[800 500 100 22]);

uilabel(fig,'Text','7C staple length =', ...
    'Position',[800 470 100 22]);
uilabel(fig,'Text','11.4 Ang (O to O)', ...
    'Position',[800 450 100 22]);

uilabel(fig,'Text','5C staple length =', ...
    'Position',[800 420 100 22]);
uilabel(fig,'Text','8.4 Ang (O to O)', ...
    'Position',[800 400 100 22]);

%Ring tilt displays
ring_plane_disp = gobjects(6,1);  % array to hold handles

for d = 1:6
    ring_plane_disp(d) = uieditfield(fig,'numeric',...
        'Position',[950 250+50*d 60 22],...
        'Value',0,'Editable','off'); % read-only
    uilabel(fig,'Text',sprintf('Glycan %d tilt (deg)',d),...
        'Position',[950 270+50*d 100 22]);
end

%Z standard deviation display
zstd_field = uieditfield(fig,'numeric', ...
    'Position',[950 600 80 22], ...
    'Editable','off', ...
    'Value',0);

uilabel(fig,'Text','σ(Z) Ang', ...
    'Position',[950 620 80 22]);

%placement sliders

placement_sliders = gobjects(5,1);
placement_sliders(1) =  uislider(fig,...
            'Position',[200 200 100 3],...
            'Limits',[-100 100],...
            'Value',0);

placement_sliders(2) =  uislider(fig,...
            'Position',[350 200 100 3],...
            'Limits',[-100 100],...
            'Value',0);

placement_sliders(3) =  uislider(fig,...
            'Position',[500 200 100 3],...
            'Limits',[-100 100],...
            'Value',0);

placement_sliders(4) =  uislider(fig,...
            'Position',[650 200 100 3],...
            'Limits',[-180 180],...
            'Value',0);

placement_sliders(5) =  uislider(fig,...
            'Position',[800 200 100 3],...
            'Limits',[-180 180],...
            'Value',0);

placement_sliders(6) =  uislider(fig,...
            'Position',[950 200 100 3],...
            'Limits',[-180 180],...
            'Value',0);

for k = 1:6
    placement_sliders(k).ValueChangingFcn = @(s,event) update_structure_drag('placement', k, event.Value);
    placement_sliders(k).ValueChangedFcn  = @update_structure; % optional: final update on release
end

uilabel(fig,'Text','x0','Position',[200 205 30 20]);
uilabel(fig,'Text','y0','Position',[350 205 30 20]);
uilabel(fig,'Text','z0','Position',[500 205 40 20]);
uilabel(fig,'Text','Rx','Position',[650 205 40 20]);
uilabel(fig,'Text','Ry','Position',[800 205 40 20]);
uilabel(fig,'Text','Rz','Position',[950 205 40 20]);

%steric clash display
clash_handle = [];
clash_label = uilabel(fig,...
    'Text','✓ No steric clashes',...
    'FontWeight','bold',...
    'Position',[780 700 200 25]);

% sliders for linker position
linker_sliders = gobjects(2,1);

linker_sliders(1) =  uislider(fig,...
            'Position',[800 300 100 3],...
            'Limits',[-180 180],...
            'Value',0);

linker_sliders(2) =  uislider(fig,...
            'Position',[800 375 100 3],...
            'Limits',[-180 180],...
            'Value',0);

uilabel(fig,'Text','Phi7','Position',[800 305 40 20]);
uilabel(fig,'Text','Psi7','Position',[800 380 40 20]);

for k = 1:2
    linker_sliders(k).ValueChangingFcn = @(s,event) update_structure_drag('linker', k, event.Value);
    linker_sliders(k).ValueChangedFcn  = @update_structure; % optional: final update on release
end

% sliders for glycosidic bonds
sliders = gobjects(15,1);
labels_t = strings(15,1);

k = 1;
for i = 1:5
    for t = ["phi","psi","omega"]
        sliders(k) = uislider(fig,...
            'Position',[50+200*(i-1) 150-60*(mod(k-1,3)) 150 3],...
            'Limits',[-180 180],...
            'Value',0);
        labels_t(k) = sprintf('%s%d',t,i);
        uilabel(fig,'Text',labels_t(k),...
            'Position',[50+200*(i-1) 155-60*(mod(k-1,3)) 50 20]);

        % --- Smooth dragging callback ---
        sliders(k).ValueChangingFcn = @(s,event) update_structure_drag('torsion', k, event.Value);

        % Optional: keep original update on release
        sliders(k).ValueChangedFcn = @update_structure; 

        k = k + 1;
    end
end

%% --- Initial plot ---
mol_handle = plot_molecule(coords,atom_sizes, atom_colors);
h_bonds = plot_bonds(coords, bonds);
zstd_field.Value = std(coords(is_heavy,3));

%% ========== CALLBACKS =====================================
    
    function save_sdf_callback(~,~)
        if isempty(stm_base_name)
            uialert(fig, 'No STM file loaded yet.', 'Save SDF');
            return
        end
    
        % Construct default SDF filename
        default_sdf = fullfile(stm_path, [stm_base_name '_fit.sdf']);
        
        % Let user confirm or change
        [f,p] = uiputfile('*.sdf', 'Save fitted structure as', default_sdf);
        if f == 0
            return
        end
    
        filename = fullfile(p,f);
        write_sdf(filename, labels, coords, bonds);
    
        disp(['SDF saved to: ', filename])
    end

    function load_sdf(~,~)
    %LOAD_SDF Read XYZ coordinates from the first MOL block in an SDF/MOL file.
    %   coords is N×3 in the exact atom order in the file.
    %
    %   Works with standard V2000 counts line and OpenBabel-style counts lines.
    
        %LOAD_SDF Read XYZ coordinates from first MOL block in an SDF/MOL file.
%   coords is N×3 in the exact atom order in the file.

        [f,p] = uigetfile({'*.sdf;*.mol','SDF/MOL files (*.sdf, *.mol)'}, 'Select SDF/MOL file');
        if isequal(f,0)
            coords = [];
            return;
        end
        fullfileName = fullfile(p,f);
    
        fid = fopen(fullfileName,'rt');
        if fid < 0
            error('Could not open file: %s', fullfileName);
        end
        c = onCleanup(@() fclose(fid));
    
        % --- Read header (3 lines) + counts line ---
        for kq = 1:3
            line = fgetl(fid);
            if ~ischar(line), error('Unexpected EOF while reading header.'); end
        end
    
        countsLine = fgetl(fid);
        if ~ischar(countsLine), error('Unexpected EOF while reading counts line.'); end
    
        % --- Parse counts line ---
        % Prefer V2000 fixed-width parsing when possible:
        % columns 1-3 = nAtoms, 4-6 = nBonds (with possible leading spaces)
        nAtoms = NaN;
    
        if numel(countsLine) >= 6
            aStr = countsLine(1:3);
            bStr = countsLine(4:6); %#ok<NASGU>
            a = str2double(strtrim(aStr));
    
            % If fixed-width gave a sane answer, use it.
            if ~isnan(a) && a > 0 && a < 100000  % sanity bound
                nAtoms = a;
            end
        end
    
        % If fixed-width failed (or weird file), fall back to token parsing
        if isnan(nAtoms)
            nums = sscanf(countsLine, '%d', 2);
            if numel(nums) >= 1
                nAtoms = nums(1);
            end
        end
    
        if isnan(nAtoms) || nAtoms <= 0
            error('Could not parse atom count from counts line: "%s"', countsLine);
        end
    
        coords = nan(nAtoms, 3);
    
        % --- Atom block: read exactly nAtoms lines ---
        for iq = 1:nAtoms
            line = fgetl(fid);
            if ~ischar(line)
                error('Unexpected EOF while reading atom line %d of %d.', iq, nAtoms);
            end
    
            xyz = sscanf(line, '%f %f %f', 3);
            if numel(xyz) ~= 3
                error('Could not parse XYZ from atom line %d: "%s"', iq, line);
            end
            coords(iq,:) = xyz(:).';
        end

        % Make the loaded SDF the new reference structure
        coords0 = coords;
        for kls = 1:numel(linker_sliders)
            linker_sliders(kls).Value = 0;
        end

        for kls = 1:numel(placement_sliders)
            placement_sliders(kls).Value = 0;
        end

        for kls = 1:numel(sliders)
            sliders(kls).Value = 0;
        end

        % Determine ring tilts
        for g = 1:6
            ring_atoms = [glycan(g).C1, glycan(g).C2, glycan(g).C3, glycan(g).C4, glycan(g).C5, glycan(g).O5];
            pts = coords(ring_atoms,:);
            V = pts - mean(pts,1);
            [~,~,Vn] = svd(V,0);
            normal = Vn(:,end);
            theta = acosd(abs(normal(3)));
            ring_plane_disp(g).Value = theta;
        end
    
        % --- update molecule plot ---
        mol_handle.XData = coords(:,1);
        mol_handle.YData = coords(:,2);
        mol_handle.ZData = coords(:,3);

        % Update bonds
        h_bonds = plot_bonds(coords, bonds, h_bonds);

        zstd_field.Value = std(coords(is_heavy,3));

        % Update staple lengths
        update_staple_length(coords)
    
        drawnow limitrate

        % Clear old clash graphics
        if ~isempty(clash_handle)
            delete(clash_handle)
            clash_handle = [];
        end

        % --- steric check ---
        [hasClash, clashPairs] = check_sterics(coords, 1.7);
        
        % Update visualization
        clash_handle = plot_clashes(ax, coords, clashPairs, clash_handle);
        
        % Update UI text
        if hasClash
            clash_label.Text = '⚠ Steric clash detected';
            clash_label.FontColor = [1 0 0];
        else
            clash_label.Text = '✓ No steric clashes';
            clash_label.FontColor = [0 0.6 0];
        end
    end
        

    function write_sdf(filename, labels, coords, bonds)
       
        fid = fopen(filename,'w');
        if fid < 0
            error('Cannot open file %s', filename);
        end
    
        c = coords(1:73,:); 
        
        natoms = size(c,1);
        nbonds = size(bonds,1);
    
        % ---- Header ----
        fprintf(fid, 'Glycan STM Fit\n');
        fprintf(fid, 'MATLAB\n');
        fprintf(fid, 'Generated from STM fitting GUI\n');
    
        % ---- Counts line ----
        fprintf(fid, '%3d%3d  0  0  0  0  0  0  0  0  0  0  0  0\n', ...
            natoms, nbonds);
    
        % ---- Atom block ----
        for s = 1:natoms
            fprintf(fid, '%10.4f%10.4f%10.4f %-2s  0  0  0  0  0  0  0  0\n', ...
                coords(s,1), coords(s,2), coords(s,3), labels{s});
        end
    
        % ---- Bond block ----
        for s = 1:nbonds
            fprintf(fid, '%3d%3d%3d  0  0  0  0\n', ...
                bonds(s,1), bonds(s,2), 1);
        end
    
        fprintf(fid, 'M  END\n');
        fprintf(fid, '$$$$\n');
    
        fclose(fid);
    end

    function h_bonds = plot_bonds(coords, bonds, existing_handle)
        X = [coords(bonds(:,1),1) coords(bonds(:,2),1)]';
        Y = [coords(bonds(:,1),2) coords(bonds(:,2),2)]';
        Z = [coords(bonds(:,1),3) coords(bonds(:,2),3)]';
        
        % Add NaNs to separate line segments
        X = [X; nan(1,size(X,2))];
        Y = [Y; nan(1,size(Y,2))];
        Z = [Z; nan(1,size(Z,2))];
        
        if nargin < 3 || isempty(existing_handle)
            h_bonds = plot3(ax, X(:), Y(:), Z(:), 'k-', 'LineWidth', 1);
            hold(ax,'on')
        else
            existing_handle.XData = X(:);
            existing_handle.YData = Y(:);
            existing_handle.ZData = Z(:);
            h_bonds = existing_handle;
        end
    end

    function R = Rz(angle_deg)
        a = deg2rad(angle_deg);
        R = [ cos(a) -sin(a)  0;
              sin(a)  cos(a)  0;
               0        0     1 ];
    end

    function R = Rx(angle_deg)
        a = deg2rad(angle_deg);
        R = [ 1   0        0;
              0  cos(a) -sin(a);
              0  sin(a)  cos(a) ];
    end

    function R = Ry(angle_deg)
        a = deg2rad(angle_deg);
        R = [ cos(a)  0  sin(a);
           0      1   0;
         -sin(a)  0  cos(a) ];
    end

    function load_stm(~,~)
        cla(ax)
        mol_handle = plot_molecule(coords,atom_sizes, atom_colors);
        h_bonds = plot_bonds(coords, bonds);
        zstd_field.Value = std(coords(is_heavy,3));
        x_calibration = 0.9935;
        y_calibration = 0.9703;
        [f, p] = uigetfile('*.sxm');
        if f==0, return; end

        % ---- store STM filename info ----
        stm_path = p;
        [~, stm_base_name, ~] = fileparts(f);
        % --------------------------------

        fullfileName = fullfile(p, f);
        [header, data] = loadsxmV4(fullfileName,-1);
        Pixels = header.scan_pixels; 
        Range = header.scan_range.*1e10;
        Range(1) = Range(1).*x_calibration;
        Range(2) = Range(2).*y_calibration; 
        img = data.Z_m_fwd.*1e9; %in nanometers
        x = linspace(0,Range(1),Pixels(1));
        y = linspace(0,Range(2),Pixels(2));
        [X,Y] = meshgrid(x,y);
        Z = zeros(size(X));
        surf_handle = surf(ax, X, Y, Z, img,...
            'EdgeColor','none',...
            'FaceColor','texturemap');
        surf_handle.HitTest = 'off';   % so clicks pass through
        colormap(ax,Julio_color)
        clim(ax,"auto");
        hold(ax,'on')
        mol_handle = plot_molecule(coords, atom_sizes, atom_colors, mol_handle);
        zstd_field.Value = std(coords(is_heavy,3));
    end

    function update_structure(~,~)
        coords = coords0;

        % --- initial placement ---
        p = [placement_sliders.Value];
        coords = rigid_place(coords,...
            p(1),p(2),p(3),...
            p(4),p(5),p(6), glycan);

        % --- glycosidic torsions ---
        s = [sliders.Value];
        idx = 1;

        for g = 1:5
            omega = s(idx); 
            psi   = s(idx+1); 
            phi   = s(idx+2);
            idx = idx + 3;
            
            % ω: C5–C6
            atom_list = get_downstream_atoms(g,'omega',glycan);
            coords = rotate_subtree(coords,...
                glycan(g).C5, glycan(g).C6,...
                atom_list, omega);

            % ψ: C6–O6
            atom_list = get_downstream_atoms(g,'psi',glycan);
            coords = rotate_subtree(coords,...
                glycan(g).C6, glycan(g+1).O1,...
                atom_list, psi);

            atom_list = get_downstream_atoms(g,'phi',glycan);
            coords = rotate_subtree(coords,...
                glycan(g+1).O1, glycan(g+1).C1,...
                atom_list, phi);
            
        end

        % Linker torsions
        l = [linker_sliders.Value];

        phi = l(1);
        psi = l(2);
        atom_list = get_downstream_atoms(7,'linker1',glycan);
        coords = rotate_subtree(coords, glycan(1).C1, glycan(1).O1, atom_list, phi);

        atom_list = get_downstream_atoms(7,'linker2',glycan);
        coords = rotate_subtree(coords, glycan(1).O1, glycan(7).C1, atom_list, psi);
        
        % Determine ring tilts
        for g = 1:6
            ring_atoms = [glycan(g).C1, glycan(g).C2, glycan(g).C3, glycan(g).C4, glycan(g).C5, glycan(g).O5];
            pts = coords(ring_atoms,:);
            V = pts - mean(pts,1);
            [~,~,Vn] = svd(V,0);
            normal = Vn(:,end);
            theta = acosd(abs(normal(3)));
            ring_plane_disp(g).Value = theta;
        end

        
        % Update molecular coordinates
        mol_handle.XData = coords(:,1);
        mol_handle.YData = coords(:,2);
        mol_handle.ZData = coords(:,3);

        % Update molecular bonds
        h_bonds = plot_bonds(coords, bonds, h_bonds);
        
        % Update z_stad
        zstd_field.Value = std(coords(is_heavy,3));

        % Update staple lengths
        update_staple_length(coords)
    
        drawnow limitrate
    
        % Clear old clash graphics
        if ~isempty(clash_handle)
            delete(clash_handle)
            clash_handle = [];
        end

        % --- steric check ---
        [hasClash, clashPairs] = check_sterics(coords, 1.7);
                
        % Update visualization
        clash_handle = plot_clashes(ax, coords, clashPairs, clash_handle);
        
        % Update UI text
        if hasClash
            clash_label.Text = '⚠ Steric clash detected';
            clash_label.FontColor = [1 0 0];
        else
            clash_label.Text = '✓ No steric clashes';
            clash_label.FontColor = [0 0.6 0];
        end
    end

    function update_structure_drag(type, slider_idx, slider_value)
        coords = coords0; % start from original coordinates
    
        % --- get current placement values ---
        p = [placement_sliders.Value];
        if strcmp(type,'placement')
            p(slider_idx) = slider_value; % replace currently dragged placement slider
        end
    
        % --- apply rigid placement ---
        coords = rigid_place(coords, p(1), p(2), p(3), p(4), p(5),p(6),glycan);
    
        % --- get current torsion values ---
        s = [sliders.Value];
        if strcmp(type,'torsion')
            s(slider_idx) = slider_value; % replace currently dragged torsion slider
        end
    
        % --- apply glycosidic torsions ---
        idx = 1;
        for g = 1:5
            omega = s(idx); 
            psi   = s(idx+1); 
            phi   = s(idx+2);
            idx = idx + 3;
    
            % ω rotation
            atom_list = get_downstream_atoms(g,'omega',glycan);
            coords = rotate_subtree(coords, glycan(g).C5, glycan(g).C6, atom_list, omega);
    
            % ψ rotation
            atom_list = get_downstream_atoms(g,'psi',glycan);
            coords = rotate_subtree(coords, glycan(g).C6, glycan(g+1).O1, atom_list, psi);
    
            % φ rotation
            atom_list = get_downstream_atoms(g,'phi',glycan);
            coords = rotate_subtree(coords, glycan(g+1).O1, glycan(g+1).C1, atom_list, phi);
        end

        % apply linker torsions
        l = [linker_sliders.Value];
        if strcmp(type,'linker')
            l(slider_idx) = slider_value; % replace currently dragged placement slider
        end

        phi = l(1);
        psi = l(2);
        atom_list = get_downstream_atoms(7,'linker1',glycan);
        coords = rotate_subtree(coords, glycan(1).C1, glycan(1).O1, atom_list, phi);

        atom_list = get_downstream_atoms(7,'linker2',glycan);
        coords = rotate_subtree(coords, glycan(1).O1, glycan(7).C1, atom_list, psi);

        % Determine ring tilts
        for g = 1:6
            ring_atoms = [glycan(g).C1, glycan(g).C2, glycan(g).C3, glycan(g).C4, glycan(g).C5, glycan(g).O5];
            pts = coords(ring_atoms,:);
            V = pts - mean(pts,1);
            [~,~,Vn] = svd(V,0);
            normal = Vn(:,end);
            theta = acosd(abs(normal(3)));
            ring_plane_disp(g).Value = theta;
        end
    
        % --- update molecule plot ---
        mol_handle.XData = coords(:,1);
        mol_handle.YData = coords(:,2);
        mol_handle.ZData = coords(:,3);

        % Update bonds
        h_bonds = plot_bonds(coords, bonds, h_bonds);

        zstd_field.Value = std(coords(is_heavy,3));

        % Update staple lengths
        update_staple_length(coords)
    
        drawnow limitrate

        % Clear old clash graphics
        if ~isempty(clash_handle)
            delete(clash_handle)
            clash_handle = [];
        end

        % --- steric check ---
        [hasClash, clashPairs] = check_sterics(coords, 1.7);
        
        % Update visualization
        clash_handle = plot_clashes(ax, coords, clashPairs, clash_handle);
        
        % Update UI text
        if hasClash
            clash_label.Text = '⚠ Steric clash detected';
            clash_label.FontColor = [1 0 0];
        else
            clash_label.Text = '✓ No steric clashes';
            clash_label.FontColor = [0 0.6 0];
        end
    end

    function atom_list = get_downstream_atoms(current_glycan,current_bond_axis,glycan_struct)
        switch current_bond_axis
            case 'omega'
                c = struct2cell(glycan_struct(current_glycan+1:6));          % Convert struct to cell array
                c = c(~cellfun(@isempty, c));        % Keep only non-empty cells
                atom_list = cell2mat(c); 
                atom_list = [atom_list; glycan_struct(current_glycan).H1; glycan_struct(current_glycan).H2];
                
            case 'psi'
                c = struct2cell(glycan_struct(current_glycan+1:6));          % Convert struct to cell array
                c = c(~cellfun(@isempty, c));        % Keep only non-empty cells
                atom_list = cell2mat(c); 
                O6_val = glycan_struct(current_glycan+1).O1;
                atom_list(atom_list == O6_val) = [];
            case 'phi'
                c = struct2cell(glycan_struct(current_glycan+1:6));          % Convert struct to cell array
                c = c(~cellfun(@isempty, c));        % Keep only non-empty cells
                atom_list = cell2mat(c); 
                O6_val = glycan_struct(current_glycan+1).O1;
                C1_val = glycan_struct(current_glycan+1).C1;
                atom_list(atom_list == O6_val) = [];
                atom_list(atom_list == C1_val) = [];
            case 'linker1'
                c = struct2cell(glycan_struct(current_glycan));  
                c = c(~cellfun(@isempty, c));        % Keep only non-empty cells
                atom_list = cell2mat(c);
            case 'linker2'
                c = struct2cell(glycan_struct(current_glycan));  
                c = c(~cellfun(@isempty, c));        % Keep only non-empty cells
                atom_list = cell2mat(c);
                C1_val = glycan_struct(current_glycan).C1;
                atom_list(atom_list == C1_val) = [];    
        end
    end

    function coords = rotate_subtree(coords, i, j, atom_list, angle_deg)
    
        % Convert degrees to radians
        theta = deg2rad(angle_deg);
    
        % Axis definition
        A = coords(i,:);
        B = coords(j,:);
        u = B - A;
        u = u / norm(u);   % unit vector
    
        % Rodrigues rotation matrix
        ux = u(1); uy = u(2); uz = u(3);
    
        K = [   0   -uz   uy;
              uz     0  -ux;
             -uy    ux    0 ];
    
        R = eye(3)*cos(theta) + ...
            (1 - cos(theta))*(u'*u) + ...
            sin(theta)*K;
    
        % Apply rotation to downstream atoms
        P = coords(atom_list,:) - A;   % Nx3
        coords(atom_list,:) = (R*P')' + A;
    end

    function [labels, coords] = load_xyz_with_labels(filename)

        fid = fopen(filename,'r');
        if fid < 0
            error('Could not open file %s', filename);
        end
    
        % Read number of atoms (first line)
        natoms = str2double(fgetl(fid));
    
        % Skip comment line
        fgetl(fid);
    
        labels = cell(natoms,1);
        coords = zeros(natoms,3);
    
        for l = 1:natoms
            line = fgetl(fid);
            parts = strsplit(strtrim(line));
            labels{l} = parts{1};  % atom label (C, O, H)
            coords(l,:) = str2double(parts(2:4));  % x y z
        end
    
        fclose(fid);
    end

    function h = plot_molecule(c, atom_sizes, atom_colors, existing_handle)
        if nargin < 4 || isempty(existing_handle)
            % Create single scatter3 for all atoms
            h = scatter3(ax, c(:,1), c(:,2), c(:,3), ...
            atom_sizes(:), atom_colors, ...
            'filled', ...
            'MarkerEdgeColor','k', ...
            'LineWidth',0.5);
            hold(ax,'on')
        else
            % Update existing scatter3 object
            h = existing_handle;
            h.XData = c(:,1);
            h.YData = c(:,2);
            h.ZData = c(:,3);
        end
    end

    function c = rigid_place(c, x0, y0, z0, rx, ry, rz, glycan)

        % --- get geometric center of glycan 1 ---
        atoms_g1 = struct2cell(glycan(1));
        atoms_g1 = atoms_g1(~cellfun(@isempty, atoms_g1));
        atoms_g1 = cell2mat(atoms_g1);
    
        center = mean(c(atoms_g1,:), 1);
    
        % --- move glycan-1 center to origin ---
        c = c - center;
    
        % --- rotations about glycan-1 center ---
        c = (Rx(rx) * c')';
        c = (Ry(ry) * c')';
        c = (Rz(rz) * c')';
    
        % --- translate to STM position ---
        c(:,1) = c(:,1) + x0;
        c(:,2) = c(:,2) + y0;
        c(:,3) = c(:,3) + z0;
    end

    function [hasClash, clashPairs] = check_sterics(coords, cutoff)
   
        if nargin < 4
            cutoff = 1.6;
        end
    
        hasClash   = false;
        clashPairs = [];
        
        for glc = 1:numel(glycan)
            %Distance matrix
            D = pdist2(coords(atoms(glc).self,:), coords(atoms(glc).other,:));
            [u,j] = find(D < cutoff);
            if ~isempty(u)
                hasClash = true;
                clashPairs = [clashPairs;
                              atoms(glc).self(u), atoms(glc).other(j)];
            end

            if ~isempty(clashPairs)
                clashPairs = sort(clashPairs,2);
                clashPairs = unique(clashPairs,'rows');
            end
        end
    end

    function h = plot_clashes(ax, coords, clashPairs, existing_handle)

        if isempty(clashPairs)
            if nargin == 4 && ~isempty(existing_handle)
                delete(existing_handle)
            end
            h = gobjects(0);
            return
        end
    
        if nargin < 4 || isempty(existing_handle)
            h = gobjects(size(clashPairs,1),1);
            for u = 1:size(clashPairs,1)
                v = clashPairs(u,1);
                j = clashPairs(u,2);
                h(u) = plot3(ax,...
                    [coords(v,1), coords(j,1)],...
                    [coords(v,2), coords(j,2)],...
                    [coords(v,3), coords(j,3)],...
                    'r-','LineWidth',2);
            end
        else
            h = existing_handle;
            for u = 1:numel(h)
                v = clashPairs(u,1);
                j = clashPairs(u,2);
                h(u).XData = [coords(v,1), coords(j,1)];
                h(u).YData = [coords(v,2), coords(j,2)];
                h(u).ZData = [coords(v,3), coords(j,3)];
            end
        end
    end

    function update_staple_length(coords)
        staple_26 = [glycan(2).O4, glycan(6).O3];
        staple_24 = [glycan(2).O4, glycan(4).O3];
        pts_26= coords(staple_26,:);
        distance_26 = sqrt(sum((pts_26(2,:) - pts_26(1,:)).^2));
        pts_24 = coords(staple_24,:);
        distance_24 = sqrt(sum((pts_24(2,:) - pts_24(1,:)).^2));
        staple_length_disp(1).Value = distance_26;
        staple_length_disp(2).Value = distance_24;
    end

end