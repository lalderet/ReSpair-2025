clear
%close all

load('lookuptable/F_interP.mat') %travel time table 

load('lookuptable/F_interS.mat') % true travel time table

load('process_input/stationxyz.mat') % for plotting

load('process_input/cataxyz.mat') % for plotting

load('rerecat.mat')

EQxT = cataxyz(:,1);
EQyT = cataxyz(:,2);
EQzT = cataxyz(:,3);

numStations = length(stationxyz(:,1));

fid = fopen('process_input/stationsreduce.txt','r');
if fid == -1
     error('Cannot open stationsreduce.txt');
end
% % Read file; adjust format if needed (here: string, float, float, integer)
dataSTAT = textscan(fid, '%s %f %f %d', 'MultipleDelimsAsOne', true);
fclose(fid);
stationReducedIDs = dataSTAT{1};  % cell array of station IDs (e.g., {'ADA','ASK','BRUN',...})


%reference error in epicentral locations, L1 norm!

options = optimoptions('fmincon','Display','none','Algorithm','sqp');
NEQ = length(EQxT);
iter = NEQ;



for n = 1:iter

% Given identifier n and threshold NCOMBthres
% For example:
% your identifying index
NCOMBthres = 10;   % your threshold value for NCOMB, linked pairs to an event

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
        if fileNCOMB > NCOMBthres
            fullPath = fullfile('blocks', fileName);
            fprintf('Loading file: %s (NCOMB = %d)\n', fileName, fileNCOMB);
            NCOMB = fileNCOMB;
            load(fullPath);
            % Now loadedData contains the variables saved in the file.

            fprintf('Reloc of all events to event %d \n', n);
            for j = 1:NCOMB   
        
             othereventID = blocks{j}{1};

        
             DT = blocks{j}{3}';
             CO = blocks{j}{4}';
             if length(DT)>m
                resultMat = matchtolines(stationReducedIDs,blocks{j}{2});
                Tref = unfoldtravelS(F_interP,F_interS,EQxS(n),EQyS(n),EQzS(n),resultMat,stationxyz);
                normamis = (length(DT) - 4)*norm(CO,2);
                DTmis = @(m) (norm(CO.*DT - CO.*(Tref - unfoldtravelS(F_interP,F_interS, EQxS(othereventID) + m(1), EQyS(othereventID) + m(2), EQzS(othereventID) + m(3), resultMat,stationxyz)) + m(4),2))/normamis;
        
                lb = [-450 -450 -450 -2.5];
                ub = -lb;
        
                [X,FVAL] = fmincon(DTmis,[0,0,0,0],[],[],[],[],lb,ub,[],options);
                 if FVAL < FVALS(othereventID)
                    EQxS(othereventID) = EQxS(othereventID) + X(1);
                    EQyS(othereventID) = EQyS(othereventID) + X(2);
                    EQzS(othereventID) = EQzS(othereventID) + X(3);
                    FVALS(othereventID) = FVAL;
                 end
             else
             %fprintf('Secondary event %d skipped, less than %d dts \n', j, m+1);   
             end

             end

%% PLOTTING             
    figure(2)
    subplot(1,2,1)
    plot(EQxT,EQyT,'ro')
  
    %plot3(station_phys(:,1),station_phys(:,2),station_phys(:,3),'kd')
    %plot3(EQxS,EQyS,EQzS,'r.')
    hold on
    %the event that was used as reference "Master"

    plot(EQxS(n),EQyS(n),'bd')

    IEQ = FVALS ~= inf;
    
    scatter(EQxS(IEQ),EQyS(IEQ),12,FVALS(IEQ),'filled')
    colorbar
    disp('number of events relocated:')
    disp(length(EQxS(IEQ)))
    hold off
    daspect([1 1 1])
    caxis([0 0.01])
    view(0,90);
   

    subplot(1,2,2)
    
 
    %plot3(station_phys(:,1),station_phys(:,2),station_phys(:,3),'kd')
    plot3(EQxT,EQyT,EQzT,'ro')
       hold on
    %the event that was used as reference "Master"

    plot3(EQxS(n),EQyS(n),EQzS(n),'bd')

    plot3(EQxS(IEQ),EQyS(IEQ),EQzS(IEQ),'k.','MarkerSize',10)

    hold off
    daspect([1 1 1])
    view(65+90,18);
    
    drawnow
%%



        else
            fprintf('File %s not loaded because NCOMB (%d) is not > threshold (%d)\n', ...
                    fileName, fileNCOMB, NCOMBthres);
            continue
        end
    else
        error('Could not parse NCOMB from filename: %s', fileName);
    end
end


end

save('rerecat','m','EQxS','EQyS','EQzS','FVALS')

function Tvals = unfoldtravelS(FP,FS,x,y,z,NM,stationxyz)

    N = length(NM(:,1));
    Tvals = zeros(1,N);
    for n = 1:N
        if NM(n,2) == 1    
        Tvals(1,n) = FP{NM(n,1)}(sqrt((x-stationxyz(NM(n,1),1)).^2 + (y-stationxyz(NM(n,1),2)).^2), z);
        elseif NM(n,2) == 2 
        Tvals(1,n) = FS{NM(n,1)}(sqrt((x-stationxyz(NM(n,1),1)).^2 + (y-stationxyz(NM(n,1),2)).^2), z);
        else
        error('P and S indexing wrong in unfolding')
        end
    end
end



