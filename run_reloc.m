clear 
close all
%Updatd Version from Elias
tic
load('lookuptable/F_interP.mat') %travel time table P

load('lookuptable/F_interS.mat') % travel time table S

load('process_input/cataxyz.mat') % loading catalog in xyz

load('process_input/stationxyz.mat') % station locations

fid = fopen('inputs/stations.txt','r');
if fid == -1
     error('Cannot open stations.txt.');
end
% % Read file; adjust format if needed (here: string, float, float, integer)
dataSTAT = textscan(fid, '%s %f %f %d', 'MultipleDelimsAsOne', true);
fclose(fid);
stationReducedIDs = dataSTAT{1};  % cell array of station IDs (e.g., {'ADA','ASK','BRUN',...})
%Set event order for Stage One, here we use magnitudes (largest first)
[~,order] = sort(cataxyz(:,4),'descend');
%these vectors need to be set as input, they are modified by the reloc
%function.
COS = order*0; %The highest sum of squared correlation coefficient for each event
FIX = order*0; %Keept track of if an event has been relocated or not (doesn't fix position, but could be used for that)


%% Setting parameters that govern the algortihm
Para.mergefac = 1.0; % between 0 and 1, if less than 1 the algorithm can 
% merge clusters using lower COS value than the best value i.e. mergefac*COS
% If you have many disconnected clusters it is worth exploring, but
% lowering increases computational cost and if too low it may cause issues.
% I don't recommend making less than 0.5
Para.plotfreq = 0; %between 0 and inf, integer, 0 means that reloc doesn't plot anything, 50 means it plots every 50 iterations
% set to 0 except when testing if you are getting results that make sense,
% slows down the code significantly if not 0.
Para.iCOS = 10; % Very important, this is the minimum sum of squared correlation coefficients used. High value restricts the code
% to use only very well constrained pairs. Is always less than number of
% stations times 2. Usually 20 means that pairs are very robust. Below 4 it
% is mostly trash. 
Para.DCOS = 0.0; %Experimental parameter, always the code to not use the best COS, I would not change from 0. 
Para.FVALTHRES = 0.25e-4; % This is a goodness of fit threshold. If this is large, e.g. 0.05, you may get very bad connections 
%messing things up. FVALS stores the goodness of fit value. It is comment
%that events that scatter have low values and it it worth exploring. 0.001
%and less usually give stable results, but results often improve when it is
%made even smaller. Setting it too small means you relocated fewer events,
%but in my experience a small value is often worth it.
%Run with 0.5e-4 and 0.25e-4 to compare spectrum of strict requirements and
%broader requirements
Para.deppenal = 1.0e-6; % In the objective function there is a penalty terms that 
%scales the depth difference between Main and Secondary event. It is common
%that there is a depth tradeoff, this penalizes big depth differences. If
%you see tubular and elongated clusters reaching significant depth range,
%you should make this smaller. If there is too much clustering in depth it
%is worth checking if this penalty term is too large. 1.0e-6 is a good
%starting point.
Para.NCOMBthres = 0; % Each file is blocks has this structure block_N_*.mat
% If N = 0 it means that the event has no pair in the dt.cc file.
% NCOMBThres skipps files this N less than or equal to NCOMBthres. I
% usually set it to 0. But it might speed things upp to only look at well
% connected events. Perhaps if there is a very large number of low N files
% you might want to make this larger than 0.




%% Stage ONE: Find good starting locations
% You run the code with a high iCOS value (minimum sum of squared correlation coefficient used to form a ling)
% This means that only the best events are used, they may get split up into
% multiple clusters.
[EQxS,EQyS,EQzS,LINK,LINKM,FVALS,TTd,COS,FIX] = reloc(F_interP,F_interS,stationxyz,cataxyz,stationReducedIDs,order,FIX,Para);
%second part of Stage One is shifting the resulting clusters to best align
%with the locations in the original catalog, this way we can hopefully get
%accurate abosulate values for the the relative locations (by averaging out the scatter in the original catalog)
ILMU = unique(LINKM); %find mother event IDs
options = optimoptions('fmincon','Display','none','Algorithm','interior-point','OptimalityTolerance',1.0e-8,'MaxIterations',1500);
                lb = 10*[-1000 -1000 -1000];
                ub = -lb;
% optimize for minimal distance to the events in the original catalog (one shift x,y,z for each cluster)
for ij = 1:length(ILMU)
    i = ILMU(ij);
Cshift = @(shift) (norm(EQxS(LINKM == i)+ shift(1) - cataxyz(LINKM == i,1),2)^2 + norm(EQyS(LINKM == i)+ shift(2) - cataxyz(LINKM == i,2),2)^2 + norm(EQzS(LINKM == i)+ shift(3) - cataxyz(LINKM == i,3),2)^2);
[shift,FVAL] = fmincon(Cshift,[0,0,0],[],[],[],[],lb,ub,[],options);
EQxS(LINKM == i) = EQxS(LINKM == i) + shift(1);      
EQyS(LINKM == i) = EQyS(LINKM == i) + shift(2);  
EQzS(LINKM == i) = EQzS(LINKM == i) + shift(3);  
end
%% STAGE 2
%Use the best correlation coefficients from stage 1 to define a new
%starting order of events
[~,order] = sort(COS,'descend');
%Shift replace events in catalog with relatively relocated events
cataxyz(:,1) = EQxS;
cataxyz(:,2) = EQyS;
cataxyz(:,3) = EQzS;
% Start over, but now with good starting positions
%PLAY AROUND with this value
Para.iCOS = 4;
[EQxS,EQyS,EQzS,LINK,LINKM,FVALS,TTd,COS,FIX] = reloc(F_interP,F_interS,stationxyz,cataxyz,stationReducedIDs,order,0*FIX,Para);


%% Stage 3
% Incrementally decrease iCOS letting in worse and worse events but using
% the COS order from the previous steps so that the code knows how to
% organize relocations in a way that it uses good events.
%Play around with this value as well to find the best match for smoothness
for iCOS = [4]
Para.FVALTHRES = 0.5e-4;
Para.iCOS = iCOS;
[~,order] = sort(COS,'descend');

% Add events from previous stage into the catalog
cataxyz(:,1) = EQxS;
cataxyz(:,2) = EQyS;
cataxyz(:,3) = EQzS;

[EQxS,EQyS,EQzS,LINK,LINKM,FVALS,TTd,COS,FIX] = reloc(F_interP,F_interS,stationxyz,cataxyz,stationReducedIDs,order,FIX,Para);

end
runtime = toc;


[FVALSUM,bigcounter] = reloc_simple_justfvals(F_interP,F_interS,stationxyz,cataxyz,stationReducedIDs,order,COS,0);
save('BBTHRESH4&4_initial-0p25e-4_stage3-10p5e-4results')
%% Define input and output file names
inputFile = fullfile('inputs','catalog.txt');  % File in folder "inputs"

folderName = 'output';
if exist(folderName, 'dir')
    rmdir(folderName, 's');  % Recursively remove the folder and its contents
end
mkdir(folderName);           % Create the new folder


%% Read the catalog file
% Assuming the file is purely numeric with 14 columns.
% You can also use dlmread if preferred.
catalogData = readmatrix(inputFile);

%% Append four new columns
% For this example we simply append four columns of zeros.
% Replace this with your own computations if needed.
numRows = size(catalogData, 1);
newColumns = zeros(numRows, 8);
%load('process_input/org.mat')
org = [64.6, -17.5];
%Chat edited below
xy_km = [EQxS(:), EQyS(:)] / 1000;

% Convert local coordinates to lon/lat using your origin
lonlat = local2lonlat([EQxS EQyS]/1000,org);

newColumns(:,2) = lonlat(1,:);
newColumns(:,3) = EQzS/1000;
newColumns(:,4) = LINK;
newColumns(:,5) = LINKM;

%Chat edited above
% Assign other output values
newColumns(:,4) = LINK;
newColumns(:,5) = LINKM;

LINKMP = LINKM;
runmo = 1;
LINKMP(LINKMP == 0) = [];
while isempty(LINKMP)==0
    mo = mode(LINKMP);
    Imo = find(LINKM == mo);

    newColumns(Imo,6) = runmo;
    Imo2 = find(LINKMP == mo);
    LINKMP(Imo2) = [];

runmo = runmo + 1;

end

max(newColumns(:,6))



newColumns(:,7) = FVALS;
newColumns(:,8) = COS;
% Combine the original data with the new columns
newCatalogData = [catalogData, newColumns];

outputFile = 'output/catalogre.txt';
fid_out = fopen(outputFile, 'w');
if fid_out == -1
    error('Cannot open output/catalogre.txt for writing.');
end

%% Define the format string for 18 columns
% For the 14 original columns we use:
%   Column 1: Year          -> '%4d'
%   Column 2: Month         -> '%02d'
%   Column 3: Day           -> '%02d'
%   Column 4: Hour          -> '%02d'
%   Column 5: Minute        -> '%02d'
%   Column 6: Second        -> '%10.6f'
%   Columns 7-13: floats    -> '%10.6f'
%   Column 14: integer      -> '%d'
%
% For the appended 4 columns (columns 15 to 18), we use '%10.6f' for each.
%
% Adjust the specifiers if your data differ.
fmt = ['%4d %02d %02d %02d %02d %10.6f %10.6f %10.6f ' ...
       '%10.5f %10.2f %10.3f %10.3f %10.3f %6d ' ...
       '%10.6f %10.6f %10.5f %6d %6d %6d %10.6f %10.6f\n'];

%% Write the data using the custom format string
for i = 1:numRows
    fprintf(fid_out, fmt, newCatalogData(i,1), newCatalogData(i,2), newCatalogData(i,3), ...
        newCatalogData(i,4), newCatalogData(i,5), newCatalogData(i,6), newCatalogData(i,7), ...
        newCatalogData(i,8), newCatalogData(i,9), newCatalogData(i,10), newCatalogData(i,11), ...
        newCatalogData(i,12), newCatalogData(i,13), newCatalogData(i,14), newCatalogData(i,15), ...
        newCatalogData(i,16), newCatalogData(i,17), newCatalogData(i,18), newCatalogData(i,19), newCatalogData(i,20), newCatalogData(i,21), newCatalogData(i,22));
end

fclose(fid_out);
fprintf('New catalog file written to %s\n', outputFile);
