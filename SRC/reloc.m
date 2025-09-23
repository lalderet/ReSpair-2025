function [EQxS,EQyS,EQzS,LINK,LINKM,FVALS,TTd,COS,FIX] = reloc(F_interP,F_interS,stationxyz,cataxyz,stationReducedIDs,order,FIX,Para)
%Updated Version from Elias
% Outputs:
% EQxS,EQyS,EQzS - x,y,z locations of each event after locations (non
% relocated events also included from cataxyz). In meters
% LINK - ID of the event used to relocated this event (element number is ID).
% LINKM - ID of the event the originated the cluster, the mother event. 
% FVALS - Goodness of fit metric, if 1, the event wasn't relocated
% TTd - The relative travel time difference, not really used for other
% things
% COS - Keeps track of the best sum of square correlation coefficients that
% has currently been used to relocate this event.
% FIX - if 0 the event has never been relocated, larger than 0, it has been
% relocated that many times.
%



NCOMBthres = Para.NCOMBthres;
mergefac = Para.mergefac;
plotfrq = Para.plotfreq ;
COSUMTHRES = Para.iCOS;
DCOS = Para.DCOS; 
FVALTHRES = Para.FVALTHRES;
deppenal = Para.deppenal;
%Compute all pairwise distances (in a vector)
d = pdist(stationxyz(:,1:2));    


%Most common distance
medDist = median(d); %used to filter event distance (migh need to be changed)

EQxT = cataxyz(:,1);
EQyT = cataxyz(:,2);
EQzT = cataxyz(:,3);
MagT = cataxyz(:,4);
rng(1)
colors = round(rand(length(EQxT),3)*10)/10; % for plotting


FVALTHRESglobal = FVALTHRES;
% optimization settings - I think I have optimized the settings, but might
% be worth revisiting
options = optimoptions('fmincon','Display','none','Algorithm','sqp','OptimalityTolerance',1.0e-12,'MaxIterations',3500,'MaxFunctionEvaluations',10000,'TypicalX',[100 100 100 0.1],'StepTolerance',5.0e-7);
%Preallocation:
REL = FIX*0;
LINK = FIX*0;
ROUNDSN = FIX*0; %keep track of how many time this event has been a main event, is used to break problematic pair loops but usually not an issue
LINKM = FIX*0;
EQxS = EQxT;
EQyS = EQyT;
EQzS = EQzT;
COS = FIX*0;
FVALS = FIX*0 + 1;
TTd = FIX*0;
mainloopv = order';

runnermain = 1;

while runnermain <= length(mainloopv)

counterval = length(mainloopv);

if runnermain == 1 || runnermain == length(mainloopv)
   n = mainloopv(runnermain);
   np = 0;
else
    np = n;
    
      counter = runnermain; 
      counterval = length(mainloopv);
      COTEMP= 0;
      IndM = runnermain;
% This routine queues events depending on what it the next relocated event
% that has the highest COS value. If none, it goes to the original event
% order (starts another cluster)
      while counter <= counterval

         if REL(mainloopv(counter)) > 0 
         if COS(mainloopv(counter)) > COTEMP && COS(mainloopv(counter))>COSUMTHRES
         COTEMP = COS(mainloopv(counter));
         IndM = counter;
         end
         end
         counter = counter + 1;

      end

      mainloopvred = mainloopv;
      mainloopvred(IndM) = [];
      if IndM~=runnermain
      mainloopv = [mainloopv(1:runnermain-1) mainloopv(IndM) mainloopv(runnermain) mainloopvred(runnermain+1:end)] ;
      end
      n = mainloopv(runnermain);

end

if np == n
error('stop')
end

% Given identifier n and threshold NCOMBthres
% For example:
% your identifying index


% Build file search pattern. This will match files like 'block_123_21.mat'
filePattern = fullfile('blocks', strcat('block_*_', num2str(n), '.mat'));
files = dir(filePattern);

if isempty(files)
    fprintf('No file found for identifier n = %d\n', n);
else
    % Assuming only one file is relevant (or choose the first one)
    fileName = files(1).name;
    
    % Extract NCOMB from the filename using a regular expression.
    % The filename pattern is assumed to be 'block_<NCOMB>_<n>.mat'
    tokens = regexp(fileName, 'block_(\d+)_', 'tokens');
    if ~isempty(tokens)
        fileNCOMB = str2double(tokens{1}{1});
 %       if fileNCOMB > NCOMBthres && ( ((FIX(n)==1 || firstround == 1) && itertotal == 1) || ((FIX(n)==1 || firstround == 1) && itertotal > 1 && sum(LINK == n)>0))
        if fileNCOMB > NCOMBthres 
  
 fullPath = fullfile('blocks', fileName);
            fprintf('Loading file: %s (NCOMB = %d)\n', fileName, fileNCOMB);
            NCOMB = fileNCOMB;
            load(fullPath);
            % Now loadedData contains the variables saved in the file.
            
            fprintf('Reloc of all events to event %d \n', n);
            fprintf('Runnermain to total percentage %d \n', round(100*runnermain/length(mainloopv)));
            fprintf('Current COSUMTHRES %d \n', COSUMTHRES);

            fprintf('length mainloopv %d \n', length(mainloopv));
            fprintf('counterval - counter %d \n', counterval - runnermain);
            fprintf('num of unique clusters %d \n', length(unique(LINKM))-1);
            forlov = 1:NCOMB;

            %donext = 0;
            ROUNDSN(n) = ROUNDSN(n) + 1;
            % if ROUNDSN(n) == 1
            % mainloopv = [mainloopv n]; 
            % end
            %cycle through all pairs for main event n


            for j = forlov  
           
        
             othereventID = blocks{j}{1};

        
             DT = blocks{j}{3}';
             CO = blocks{j}{4}';

             raddist = sqrt((EQxS(n) - EQxS(othereventID))^2+(EQyS(n) - EQyS(othereventID))^2); %distance filters
             zdist =    sqrt((EQzS(n) - EQzS(othereventID))^2);%distance filters
             Nn = sum(LINKM == LINKM(n));
             No = sum(LINKM == LINKM(othereventID));
             joinmaybe = 0;
             % this section is a complex cluster merging part
             mergezone = sum(CO) >= mergefac*COS(othereventID) - 1.0e-9  && sum(CO) > COSUMTHRES ;
             if mergezone == 1 && Nn > No && LINKM(othereventID)>0 && LINKM(n)>0
                 joinmaybe = 1;
             elseif mergezone == 1 && Nn < No && LINKM(othereventID)>0 && LINKM(n)>0
                    if runnermain<length(mainloopv)    
                    mainloopv = [mainloopv(1:runnermain) othereventID mainloopv(runnermain+1:end)];
                    else
                    mainloopv = [mainloopv(1:runnermain) othereventID];    
                    end
             elseif  mergezone == 1 && Nn == No && LINKM(othereventID)>0 && LINKM(n)>0
                  if LINKM(n) < LINKM(othereventID)
                     joinmaybe = 1;
                  elseif LINKM(n) > LINKM(othereventID)
                    if runnermain<length(mainloopv)    
                    mainloopv = [mainloopv(1:runnermain) othereventID mainloopv(runnermain+1:end)];
                    else
                    mainloopv = [mainloopv(1:runnermain) othereventID];    
                    end    
                  end
             end


             if ROUNDSN(othereventID) < 36
             mergezone = sum(CO) >= COS(othereventID) - 1.0e-9 - DCOS && sum(CO) > COSUMTHRES ;
             else
             mergezone = sum(CO) > COS(othereventID) && sum(CO) > COSUMTHRES ;
             end
             % deciding to relocate
             if ( (raddist<medDist && zdist< 2 * medDist && mergezone == 1 ) ||  joinmaybe == 1  ) 
                resultMat = matchtolines(stationReducedIDs,blocks{j}{2});
                Tref = unfoldtravelS(F_interP,F_interS,EQxS(n),EQyS(n),EQzS(n),resultMat,stationxyz);
                %if isnan(sum(Tref))==0
                normamis = (length(DT) - 4);
                %DTmis = @(m) (norm(CO.*DT - CO.*(Tref - unfoldtravelS(F_interP,F_interS, EQxS(othereventID) + m(1), EQyS(othereventID) + m(2), EQzS(othereventID) + m(3), resultMat,stationxyz)) + m(4),2))/normamis;
        
                lb = -[medDist medDist 2*medDist 2*medDist/3000];
                ub = -lb;
                try
                %EQzS(othereventID) = EQzS(othereventID) + 100;

                  DTmis = @(m) (norm(CO.*DT - CO.*(Tref - unfoldtravelS(F_interP,F_interS, EQxS(othereventID) + m(1), EQyS(othereventID) + m(2), EQzS(othereventID) + m(3), resultMat,stationxyz)) + m(4),2)^2)/normamis + deppenal*(EQzS(othereventID) + m(3) - EQzS(n))^2/1000^2;
                 if FIX(othereventID) == 0
                 [X,FVAL] = fmincon(DTmis,[0,0,0,0],[],[],[],[],lb,ub,[],options);
                 else
                  X = [0,0,0,0];
                  FVAL = 0;
                 end
                    
                 FVALTHRES = FVALTHRESglobal; 

                 if FVAL < FVALTHRES %&& LINK(n) ~= othereventID
                    EQxS(othereventID) = EQxS(othereventID) + X(1);
                    EQyS(othereventID) = EQyS(othereventID) + X(2);
                    EQzS(othereventID) = EQzS(othereventID) + X(3);
                    TTd(othereventID) = X(4);
                    FVALS(othereventID) = FVAL;
                    ILINKS = find(LINK == othereventID, 1);

                    if (~isempty(ILINKS) ||  joinmaybe == 1) && norm(X(1:3),2)>1 
 
                        if runnermain<length(mainloopv)    
                        mainloopv = [mainloopv(1:runnermain) othereventID mainloopv(runnermain+1:end)];

                        else
                        mainloopv = [mainloopv(1:runnermain) othereventID];    
                        end

                    end
                    LINK(othereventID) = n;
                    REL(othereventID) = REL(othereventID) + 1;
                        if sum(CO) >= COS(othereventID) - 1.0e-9
                        COS(othereventID) = sum(CO);
                        end
                    if LINK(n) > 0 
                    LINKM(othereventID) = LINKM(n);
                    else
                    LINKM(othereventID) = n;
                    LINKM(n) = n;
                    end
                 end
                 end
             end

            end
        end
    end
end

%% PLOTTING 
    %if rem(runnermain,plotfrq) == 0 && runnermain > 4 
    if rem(runnermain,plotfrq) == 0 && runnermain > 4 

   f2 = figure(2);
Optimal_Ratio = 1;%FVALSUM / bigcounter;

EQxT = cataxyz(:,1);
EQyT = cataxyz(:,2);
EQzT = cataxyz(:,3);
MagT = cataxyz(:,4);
rng(1)
colors = round(rand(length(EQxT),3)*10)/10; % for plotting

% Identify relocated events
IEQ = FVALS ~= 1;
Exs = EQxS(IEQ);
Eys = EQyS(IEQ);
Mag = MagT(IEQ);

% Plot original events in red
plot(EQxT, EQyT, 'r.')
hold on

% Plot relocated events in black
plot(Exs, Eys, 'k.', 'MarkerSize', 5)

% Title with total count
title({'Relocated Events', ...
       ['Total: ', num2str(sum(IEQ))]}, ...
       'FontWeight', 'bold')

% Optional: annotate threshold & ratio
xtext = min(EQxT) + 1000;
ytext = min(EQyT) - 1000;
text(xtext, ytext, ['Optimal Threshold Ratio = ', num2str(Optimal_Ratio, '%.5f')], ...
     'FontSize', 10, 'Color', 'black')

% Make it square
daspect([1 1 1])
hold off


    %Prototype 3D version of f1
    %Still a work in progredss
 
    
    
    
    

f1 = figure(1);

% Compute Optimal Threshold Ratio
%Optimal_Ratio = FVALSUM / bigcounter;

EQxT = cataxyz(:,1);
EQyT = cataxyz(:,2);
EQzT = cataxyz(:,3);
MagT = cataxyz(:,4);
rng(1)
colors = round(rand(length(EQxT),3)*10)/10; % for plotting


% Select relocated events
IEQ = FVALS ~= 1;
Exs = EQxS(IEQ);
Eys = EQyS(IEQ);
Mag = MagT(IEQ);

% Sort based on goodness of fit
[~, iE] = sort(FVALS(IEQ), 'descend');

% Cluster information
LINKMs = LINKM(IEQ);
LINKMsS = LINKMs(iE);
iEu = unique(LINKMsS);

% Generate one color per unique cluster
colors = lines(length(iEu));  

% Plot
holdonflag = 1;
for k = 1:length(iEu)
    clusterID = iEu(k);
    Im = LINKMs == clusterID;

    if sum(Im) > 20
        scatter(Exs(Im), Eys(Im), ...
            2 * ceil(10.^(1/2 * abs(Mag(Im) - min(cataxyz(:,4))))), ...
            'MarkerFaceColor', colors(k,:), ...
            'MarkerEdgeColor', colors(k,:), ...
            'MarkerFaceAlpha', 0.35, ...
            'MarkerEdgeAlpha', 0.35);
    else
        scatter(Exs(Im), Eys(Im), ...
            2 * ceil(10.^(1/2 * abs(Mag(Im) - min(cataxyz(:,4))))), ...
            'MarkerFaceColor', [0.7 0.7 0.7], ...
            'MarkerEdgeColor', [0.7 0.7 0.7], ...
            'MarkerFaceAlpha', 0.35, ...
            'MarkerEdgeAlpha', 0.35);
    end

    if holdonflag
        hold on
        holdonflag = 0;
    end
end

% Set title and annotation after plotting
title({'Clustered Relocated Events by LINKM Group', ...
       ['Optimal Threshold Ratio - ', num2str(Optimal_Ratio, '%.5f')]}, ...
       'FontWeight', 'bold');

xtext = min(Exs) + 1000;
ytext = min(Eys) - 1000;
text(xtext, ytext, 'Stage 2&3 Threshold values - 10&4', ...
     'FontSize', 10, 'Color', 'black');

hold off
daspect([1 1 1])
drawnow
    end
%%
LRM = length(mainloopv);
if runnermain < LRM
mainloopv = [mainloopv(1:runnermain) unique(mainloopv(runnermain+1:end),'stable')];
end

runnermain = runnermain + 1;

end
FIX = REL>0;
end


