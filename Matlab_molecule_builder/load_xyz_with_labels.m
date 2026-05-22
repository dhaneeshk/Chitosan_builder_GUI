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

    for i = 1:natoms
        line = fgetl(fid);
        parts = strsplit(strtrim(line));
        labels{i} = parts{1};  % atom label (C, O, H)
        coords(i,:) = str2double(parts(2:4));  % x y z
    end

    fclose(fid);
end