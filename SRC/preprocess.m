clear
%This is the updated version that Elias gave me
% folderName = 'process_input';
% if exist(folderName, 'dir')
%     rmdir(folderName, 's');  % Recursively remove the folder and its contents
% end
% mkdir(folderName);           % Create the new folder

%run reduce_stations_givendtcc.m

run xyzstations.m

folderName = 'lookuptable';
if exist(folderName, 'dir')
    rmdir(folderName, 's');  % Recursively remove the folder and its contents
end
mkdir(folderName);      % Create the new folder

run P_waveTTaskja.m
run S_waveTTaskja.m

%%USED?
fid = fopen('process_input/stationsreduce.txt','r');
if fid == -1
     error('Cannot open stationsreduce.txt');
end
% % Read file; adjust format if needed (here: string, float, float, integer)
dataSTAT = textscan(fid, '%s %f %f %d', 'MultipleDelimsAsOne', true);
fclose(fid);
stationReducedIDs = dataSTAT{1};  % cell array of station IDs (e.g., {'ADA','ASK','BRUN',...})
%This is for the new Bardarbunga data set
% new_catalog_path = 'inputs/catalog_new.txt';
% cataxyz = readmatrix(new_catalog_path);
% 
% % Save it so it can be used later just like before
% save('process_input/cataxyz.mat','cataxyz');
% iter = size(cataxyz,1);

%%
% Open the file dt.cc for reading
folderName = 'blocks';
if exist(folderName, 'dir')
    rmdir(folderName, 's');  % Recursively remove the folder and its contents
end
mkdir(folderName);      % Create the new folder
% for n = 3 %n = 1:iter
% 
% 
% 
% fid = fopen('inputs/dt.cc','r');
% if fid == -1
%     error('File dt_new.cc not found.');
% end
% 
% 
% Read all lines into a cell array
% 
% counta = 0;
% tic
% lines = {};
% hlineloc = [];
% goon = 1;
% 
% countb = 0;
% tryagain = 0;
% startblock = 0;
% filerun = 0;
% while ~feof(fid) 
% 
%     if tryagain == 0
%     tline = fgetl(fid);
%     elseif tryagain == 1
%     tryagain = 0;
%     end
% 
% 
%     if ~isempty(tline) && tline(1) == '#' && startblock == 0
%         headerNumbers = sscanf(tline, '# %d %d %f');
%             if length(headerNumbers) >= 2
%             int1 = headerNumbers(1);
%             int2 = headerNumbers(2);
%             if int1 == n || int2 == n
% 
%                 lines{countb+1} = tline;
%                 hlineloc(end + 1) = countb+1;
% 	            countb = countb + 1;
%                 startblock = 1;
%             end
%             end
%     elseif ~isempty(tline) && tline(1) == '#' && startblock == 1
%         startblock = 0;
%         tryagain = 1;
%     elseif startblock == 1
%                 lines{countb+1} = tline;
% 	            countb = countb + 1;
%     end
% filerun = filerun + 1;
% if rem(filerun,1000) == 0
%     filerun
% end
% end
% 
% if ~isempty(lines)  
% 
% 
% blocks = returnblocks(lines,n,length(hlineloc),hlineloc);
% 
%                 combined = blocks;
% 
%             Save updated file, renaming with new total count
%             Ncomb = numel(combined);
%             fname = fullfile(folderName, sprintf('block_%d_%d.mat', Ncomb, n));
%             blocks = combined; %#ok<NASGU>
%             save(fname,'blocks');   
% end
% 
% n
% fclose(fid);
% 
% end


 
%%
% Open the file dt.cc for reading
fid = fopen('inputs/dt.cc','r');
if fid == -1
    error('File dt.cc not found.');
end
load('process_input/cataxyz.mat','cataxyz');
catasize = size(cataxyz,1);
indexcata = zeros(catasize,1);
ncombs = zeros(catasize,1);
% Read all lines into a cell array

counta = 0;
while ~feof(fid)
tic
lines = {};
goon = 1;

countb = 0;
batch = 1000000; %CONTROLS HOW MUCH MEMORY IS USED: LARGER IS FASTER BUT ALSO NEEDS MORE MEMORY
while ~feof(fid) && goon
    if countb ~= 0 || counta == 0
    tline = fgetl(fid);
    end
    if ischar(tline)
        lines{countb+1} = tline;
        counta = counta + 1;
	    countb = countb + 1;
    end
    if countb >= batch
	if ~isempty(lines{countb}) && lines{countb}(1) == '#' 
        counta = counta - 1;
	    countb = countb - 1;
	    goon = 0;
	end
    end
end



ind1 = zeros(countb,1);
ind2 = zeros(countb,1);

for i = 1:countb

    currentLine = strtrim(lines{i});
    if ~isempty(lines{i}) && lines{i}(1) == '#' 
        headerNumbers = sscanf(currentLine, '# %d %d %f');
        % [Assume your header test here, e.g., checking for integer n]
        if length(headerNumbers) >= 2
            int1 = headerNumbers(1);
            int2 = headerNumbers(2);

            % Check if target integer n is in the header
            %if int1 == n || int2 == n
                ind1(i) = int1;
                ind2(i) = int2;
                % countm(i,1) = countm(i,1) + 1;
                % countm(i,1) = countm(i,1) + 1;
                % ceackm(i,countm(i,1)) = i;
                % ceackm(i,countm(i,1)) = i;
           %end

        end
    end
end
ind = unique([ind1;ind2])';
ind(ind == 0) = [];
for n = ind

I = find(ind1 == n | ind2 == n)';

blocks = returnblocks(lines,n,length(I),I);

            if indexcata(n) == 0
                combined = blocks;
            else
                fname = fullfile(folderName, sprintf('block_%d_%d.mat', ncombs(n), n));
                S = load(fname);
                combined = [S.blocks; blocks];
                delete(fname);
            end
            % Save updated file, renaming with new total count
            Ncomb = numel(combined);
            fname = fullfile(folderName, sprintf('block_%d_%d.mat', Ncomb, n));
            blocks = combined; %#ok<NASGU>
            save(fname,'blocks');   
            %             CO = blocks{j}{4}
indexcata(n) = 1;      
ncombs(n) = Ncomb; 

end

counta
toc
end

fclose(fid);
clear
