
fid = fopen('process_input/stationsreduce.txt', 'r');
if fid == -1
    error('File process_input/stationsreduce.txt not found.');
end

% Use textscan to read the file.
% '%s %f %f %f' tells MATLAB to read a string followed by three numeric values.
% The 'MultipleDelimsAsOne' option helps in case the file has varying whitespace.
data = textscan(fid, '%s %f %f %f', 'MultipleDelimsAsOne', true);
fclose(fid);

% Extract station names and numeric data
stationNames = data{1};                      % Cell array of strings (first column)
numericMatrix = [data{2}, data{3}, data{4}];   % Numeric matrix (columns 2-4)

% Combine into a cell array: first element for strings, second for numeric matrix
result = {stationNames, numericMatrix};

org=mean(numericMatrix(:,[2 1]));
xy = 1000*lonlat2local(numericMatrix(:,[2 1]), org);

stationxyz = [xy(:,1), xy(:,2), -numericMatrix(:,3)];
save("process_input/org","org")
save("process_input/stationxyz","stationxyz")

cata = load('inputs/catalog_new.txt');

cataxyz = [1000*lonlat2local(cata(:,[8 7]), org) 1000*cata(:,9) cata(:,10)]; %X Y Depth Mag ID

save("process_input/cataxyz","cataxyz")
