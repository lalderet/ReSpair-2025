clear

%% Step 1: Read dt.cc and collect station IDs
fid_dt = fopen('inputs/dt.cc','r');
if fid_dt == -1
    error('Cannot open dt.cc');
end
dt_ids = {};  % cell array to store station IDs from dt.cc

while ~feof(fid_dt)
    tline = strtrim(fgetl(fid_dt));
    if isempty(tline)
        continue;
    end
    % Skip header lines that start with '#'
    if tline(1)=='#'
        continue;
    end
    % Parse the data line (assumes format: id num num letter)
    tokens = textscan(tline, '%s %f %f %s');
    if ~isempty(tokens{1})
        dt_ids{end+1} = tokens{1}{1};
    end
end
fclose(fid_dt);

% Get unique station IDs from dt.cc
dt_ids = unique(dt_ids);

%% Step 2: Read stations.txt to load station IDs and numeric values
fid_st = fopen('inputs/stations.txt','r');
if fid_st == -1
    error('Cannot open stations.txt');
end
% Assume stations.txt has format: id, num, num, num
data = textscan(fid_st, '%s %f %f %f', 'MultipleDelimsAsOne', true);
fclose(fid_st);

stations_ids = data{1};  % cell array of station IDs from stations.txt
latitudes   = data{2};
longitudes  = data{3};
values      = data{4};

%% Step 3: Check which stations in stations.txt are present in dt.cc
selected = ismember(stations_ids, dt_ids);

% Reduced data
reduced_ids   = stations_ids(selected);
reduced_lat   = latitudes(selected);
reduced_lon   = longitudes(selected);
reduced_val   = values(selected);

%% Step 4: Write the reduced stations to stationsreduce.txt
fid_out = fopen('process_input/stationsreduce.txt','w');
if fid_out == -1
    error('Cannot open stationsreduce.txt for writing');
end


% Write each line; adjust formatting as desired
for i = 1:length(reduced_ids)
    fprintf(fid_out, '%-6s %10.5f %10.5f %5d\n', reduced_ids{i}, reduced_lat(i), reduced_lon(i), reduced_val(i));
end

fclose(fid_out);
disp('Reduced station list has been written to process_input/stationsreduce.txt');
