function resultMat = matchtolines(stationReducedIDs,block)

% %% Part 1: Load the reduced stations file
% % Assumes stationsreduce.txt has lines like:
% % ADA      65.01879  -15.57452   443
% fid = fopen('stationsreduce.txt','r');
% if fid == -1
%     error('Cannot open stationsreduce.txt');
% end
% % Read file; adjust format if needed (here: string, float, float, integer)
% data = textscan(fid, '%s %f %f %d', 'MultipleDelimsAsOne', true);
% fclose(fid);
% stationReducedIDs = data{1};  % cell array of station IDs (e.g., {'ADA','ASK','BRUN',...})

%% Part 2: Define (or load) the dt.cc block station names
% For example, after processing dt.cc you obtained the following cell array:
dtBlockIDs =  block;

%% Part 3: For each dt.cc station name, find the index in the reduced stations file
% and set a flag: 1 if the suffix is 'P', 2 if it is 'S'.
numEntries = numel(dtBlockIDs);
resultMat = zeros(numEntries, 2);

for i = 1:numEntries
    % Split the combined station string (e.g., 'BRUN_S') into root and suffix
    parts = strsplit(dtBlockIDs{i}, '_');
    if numel(parts) < 2
        error('Unexpected format in dtBlockIDs: %s', dtBlockIDs{i});
    end
    root = parts{1};
    suffix = parts{2};
    
    % Find the station in the reduced list (exact match)
    idx = find(strcmp(stationReducedIDs, root));
    if isempty(idx)
        warning('Station %s not found in stationsreduce.txt. Skipping...', root);
        continue;
    end
    
    % First column is the index (line number in the reduced file)
    resultMat(i, 1) = idx;
    
    % Second column: flag = 1 if suffix is 'P', 2 if 'S'
    if strcmp(suffix, 'P')
        resultMat(i, 2) = 1;
    elseif strcmp(suffix, 'S')
        resultMat(i, 2) = 2;
    else
        error('Unknown suffix %s for station %s', suffix, root);
    end
end

%% Part 4: Display the resulting matrix
% Each row corresponds to a dt.cc entry; first column is the station line number,
% second column is the flag (1 for P, 2 for S)
%disp('Resulting index/flag matrix:');
% disp(resultMat);
