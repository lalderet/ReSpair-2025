function [FVALSUM,bigcounter] = reloc_simple_justfvals(F_interP,F_interS,stationxyz,cataxyz,stationReducedIDs,order,COS,NCOMBthres)



%Compute all pairwise distances (in a vector)
d = pdist(stationxyz(:,1:2));    


%Most common distance
medDist = median(d); %used to filter event distance (migh need to be changed)

EQxT = cataxyz(:,1);
EQyT = cataxyz(:,2);
EQzT = cataxyz(:,3);
MagT = cataxyz(:,4);
colors = round(rand(length(EQxT),3)*10)/10;
FVALTHRES = 1.0e-3;

FVALTHRESglobal = FVALTHRES;


NEQ = length(EQxT);
iter = NEQ;

FIX = EQxT*0;

LINK = FIX*0;
ROUNDSN = FIX*0;
LINKM = FIX*0;
EQxS = EQxT;
EQyS = EQyT;
EQzS = EQzT;
FVALS = FIX*0 + 1;
TTd = FIX*0;
mainloopv = order';

runnermain = 1;
bigcounter = 1;
FVALSUM = 0;
while runnermain <= length(mainloopv)

counterval = length(mainloopv);

   n = mainloopv(runnermain);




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
            
            fprintf(' all events to event %d \n', n);
            fprintf('Runnermain to total percentage %d \n', round(100*runnermain/length(mainloopv)));

            fprintf('length mainloopv %d \n', length(mainloopv));
            fprintf('counterval - counter %d \n', counterval - runnermain);
            forlov = 1:NCOMB;

            if COS(n)>0
            for j = forlov  
           
        
             othereventID = blocks{j}{1};

        
             DT = blocks{j}{3}';
             CO = blocks{j}{4}';
             if COS(othereventID)>0
                resultMat = matchtolines(stationReducedIDs,blocks{j}{2});
                Tref = unfoldtravelS(F_interP,F_interS,EQxS(n),EQyS(n),EQzS(n),resultMat,stationxyz);
                %if isnan(sum(Tref))==0
                normamis = 1;
                %DTmis = @(m) (norm(CO.*DT - CO.*(Tref - unfoldtravelS(F_interP,F_interS, EQxS(othereventID) + m(1), EQyS(othereventID) + m(2), EQzS(othereventID) + m(3), resultMat,stationxyz)) + m(4),2))/normamis;
        

                %try
                %EQzS(othereventID) = EQzS(othereventID) + 100;

                 DTmis = @(m) (DT - (Tref - unfoldtravelS(F_interP,F_interS, EQxS(othereventID) + m(1), EQyS(othereventID) + m(2), EQzS(othereventID) + m(3), resultMat,stationxyz)) + m(4));
                 FVALV = DTmis([0,0,0,0]);
                 if ~isnan(FVALV)
                 FVALADD = norm(FVALV - mean(FVALV),2)^2;
                 FVALSUM = FVALSUM + FVALADD;
                 bigcounter = bigcounter + length(DT);
                 end

 
                    


 
                %end
             end
             end

             end
        end
    end
end

runnermain = runnermain + 1;
end

end







