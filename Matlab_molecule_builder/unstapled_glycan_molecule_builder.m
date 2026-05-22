%Author: G. Dhaneesh Kumar 
%Creation Date: 03/12/2025
%e-mail: d.gopalakrishnan@fkf.mpg.de/dhaneeshkumar@outlook.com

%% Initialize the script
addpath(genpath('G:\My Drive\Research\MatLab Procedures'));
load('G:\My Drive\Research\MatLab Procedures\Dhaneesh Scripts\STM Image Analysis\Colourmaps\Colourmaps.mat');
Julio_color = Colours.Julio;

%% First we load an XYZ of a molecule and it's indexes
[labels, coords] = load_xyz_with_labels('Unstapled_zigzag_v1.xyz');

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

glycan(1).H1 = 76 - ind_start;
glycan(1).H2 = 77 - ind_start;
glycan(1).H3 = 78 - ind_start;
glycan(1).H4 = 79 - ind_start;
glycan(1).H5 = 80 - ind_start;
glycan(1).H6 = 81 - ind_start;
glycan(1).H7 = 82 - ind_start;
glycan(1).H8 = 83 - ind_start;
glycan(1).H9 = 84 - ind_start;
glycan(1).H10 = 85 - ind_start;
glycan(1).H11 = 148 - ind_start;

glycan(2).H1 = 86 - ind_start;
glycan(2).H2 = 87 - ind_start;
glycan(2).H3 = 88 - ind_start;
glycan(2).H4 = 89 - ind_start;
glycan(2).H5 = 90 - ind_start;
glycan(2).H6 = 91 - ind_start;
glycan(2).H7 = 92 - ind_start;
glycan(2).H8 = 93 - ind_start;
glycan(2).H9 = 94 - ind_start;
glycan(2).H10 = 95 - ind_start;

glycan(3).H1 = 96 - ind_start;
glycan(3).H2 = 97 - ind_start;
glycan(3).H3 = 98 - ind_start;
glycan(3).H4 = 99 - ind_start;
glycan(3).H5 = 100 - ind_start;
glycan(3).H6 = 101 - ind_start;
glycan(3).H7 = 102 - ind_start;
glycan(3).H8 = 103 - ind_start;
glycan(3).H9 = 104 - ind_start;
glycan(3).H10 = 105 - ind_start;

glycan(4).H1 = 106 - ind_start;
glycan(4).H2 = 107 - ind_start;
glycan(4).H3 = 108 - ind_start;
glycan(4).H4 = 109 - ind_start;
glycan(4).H5 = 110 - ind_start;
glycan(4).H6 = 111 - ind_start;
glycan(4).H7 = 112 - ind_start;
glycan(4).H8 = 113 - ind_start;
glycan(4).H9 = 114 - ind_start;
glycan(4).H10 = 115 - ind_start;

glycan(5).H1 = 116 - ind_start;
glycan(5).H2 = 117 - ind_start;
glycan(5).H3 = 118 - ind_start;
glycan(5).H4 = 119 - ind_start;
glycan(5).H5 = 120 - ind_start;
glycan(5).H6 = 121 - ind_start;
glycan(5).H7 = 122 - ind_start;
glycan(5).H8 = 123 - ind_start;
glycan(5).H9 = 124 - ind_start;
glycan(5).H10 = 147 - ind_start;

glycan(6).H1 = 125 - ind_start; **
glycan(6).H2 = 126 - ind_start;
glycan(6).H3 = 127 - ind_start;
glycan(6).H4 = 128 - ind_start;
glycan(6).H5 = 129 - ind_start;
glycan(6).H6 = 130 - ind_start;
glycan(6).H7 = 131 - ind_start;
glycan(6).H8 = 132 - ind_start;
glycan(6).H9 = 133 - ind_start;
glycan(6).H10 = 134 - ind_start;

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



%% Functions that we need 
function coords = rotate_subtree(coords, pivot1, pivot2, atom_list, angle_deg)

    % extract coordinates of the bond axis atoms
    P1 = coords(pivot1, :);
    P2 = coords(pivot2, :);

    % axis unit vector
    u = (P2 - P1);
    u = u / norm(u);

    % build rotation matrix (Rodrigues' formula)
    theta = deg2rad(angle_deg);
    ux=u(1); uy=u(2); uz=u(3);

    R = [cos(theta)+ux^2*(1-cos(theta)),   ux*uy*(1-cos(theta))-uz*sin(theta), ux*uz*(1-cos(theta))+uy*sin(theta);
         uy*ux*(1-cos(theta))+uz*sin(theta), cos(theta)+uy^2*(1-cos(theta)),   uy*uz*(1-cos(theta))-ux*sin(theta);
         uz*ux*(1-cos(theta))-uy*sin(theta), uz*uy*(1-cos(theta))+ux*sin(theta), cos(theta)+uz^2*(1-cos(theta))];

    % apply the transformation
    for i = atom_list
        v = coords(i,:) - P1;      % translate to origin
        v_rot = (R * v')';         % rotate
        coords(i,:) = v_rot + P1;  % translate back
    end
end

