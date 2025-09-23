function blocks = returnblocks(lines,n,count,checklines)

% First pass: count matching headers


% Preallocate blocks cell array
blocks = cell(count,1);
i = 1;
bidx = 0;
for i = checklines
    currentLine = strtrim(lines{i});
    if ~isempty(currentLine) && currentLine(1) == '#'
        % Parse header line; expected format: "# int1 int2 0.0"
        headerNumbers = sscanf(currentLine, '# %d %d %f');
        
            int1 = headerNumbers(1);
            int2 = headerNumbers(2);
            flag = 0;
            % Check if target integer n is in the header
            if int1 == n
                flag = 1;  % n is in the first position; data as is.
                otherInt = int2;
            elseif int2 == n
                flag = 2;  % n is in the second position; second column sign reversed.
                otherInt = int1;
            end
            % Process block if the header contains n
            if flag > 0
                % Temporary arrays for the block data

                il = i + 1;      % i + 1 Advance to data lines
                combNames = cell(400,1); %assuming that one pair cannot have more than 400 events for preallocation
                col2 = zeros(400,1);
                col3 = zeros(400,1);
                counteril = 1;
                while il <= length(lines) &&  counteril <= 400 && ~( ~isempty(lines{il}) && lines{il}(1)=='#')
                    % Read the data line: expected format "name num num letter"
                    data = textscan(lines{il}, '%s %f %f %s');
                    if ~isempty(data{1})
                        currentName = data{1}{1};
                        num2 = data{2};
                        num3 = data{3};
                        letter = data{4}{1};
                        % Adjust second column if flag==2
                        if flag == 2
                            num2 = -num2;
                        end
                        % Create combined identifier: e.g., "KOLL_S"
                        combinedStr = [currentName, '_', letter];
                        % Append the data
                        combNames{counteril,1} = combinedStr;
                        col2(counteril,1) = num2;
                        col3(counteril,1) = num3;
                        counteril = counteril + 1;
                    end
                    
                il = il + 1;
                end
                combNames = combNames(1:counteril-1,1);
                col2 = col2(1:counteril-1,1);
                col3 = col3(1:counteril-1,1);
                % Check for duplicates in combNames.
                % For duplicate entries, keep the one with the larger third column value.
                uniqueNames = unique(combNames, 'stable');
                finalNames = cell(length(uniqueNames),1);
                finalCol2 = zeros(length(uniqueNames),1);
                finalCol3 = zeros(length(uniqueNames),1);
                for j = 1:length(uniqueNames)
                    % Find indices corresponding to the current unique identifier
                    idx = find(strcmp(combNames, uniqueNames{j}));
                    if length(idx) == 1
                        finalNames{j,1} = uniqueNames{j};
                        finalCol2(j,1) = col2(idx);
                        finalCol3(j,1) = col3(idx);
                    else
                        % More than one occurrence: pick the one with the maximum third column value.
                        [~, maxIdxLocal] = max(col3(idx));
                        bestIdx = idx(maxIdxLocal);
                        finalNames{j,1} = uniqueNames{j};
                        finalCol2(j,1) = col2(bestIdx);
                        finalCol3(j,1) = col3(bestIdx);
                    end
                end

                % Save the block in the cell array:
                % Each block is structured as { otherInteger, combinedIdentifiers, col2, col3 }
                bidx = bidx + 1;
                blocks{bidx} = {otherInt, finalNames, finalCol2, finalCol3};
            else
                error('checklines does not contain n')
            end

    else
        error('checkline isnt a headerline')
    end
end



% % Preallocate blocks cell array
% blocks = cell(count,1);
% i = 1;
% bidx = 0;
% for i = checklines
%     currentLine = strtrim(lines{i});
%     if ~isempty(currentLine) && currentLine(1) == '#'
%         % Parse header line; expected format: "# int1 int2 0.0"
%         headerNumbers = sscanf(currentLine, '# %d %d %f');
%         if length(headerNumbers) >= 2
%             int1 = headerNumbers(1);
%             int2 = headerNumbers(2);
%             flag = 0;
%             % Check if target integer n is in the header
%             if int1 == n
%                 flag = 1;  % n is in the first position; data as is.
%                 otherInt = int2;
%             elseif int2 == n
%                 flag = 2;  % n is in the second position; second column sign reversed.
%                 otherInt = int1;
%             end
%             % Process block if the header contains n
%             if flag > 0
%                 % Temporary arrays for the block data
%                 combNames = {};  % Combined identifier strings, e.g. "NAME_LETTER"
%                 col2 = [];       % Second column (numeric, possibly adjusted)
%                 col3 = [];       % Third column (numeric)
%                 i = i + 1;       % Advance to data lines
%                 while i <= length(lines) && ~( ~isempty(lines{i}) && lines{i}(1)=='#')
%                     % Read the data line: expected format "name num num letter"
%                     data = textscan(lines{i}, '%s %f %f %s');
%                     if ~isempty(data{1})
%                         currentName = data{1}{1};
%                         num2 = data{2};
%                         num3 = data{3};
%                         letter = data{4}{1};
%                         % Adjust second column if flag==2
%                         if flag == 2
%                             num2 = -num2;
%                         end
%                         % Create combined identifier: e.g., "KOLL_S"
%                         combinedStr = [currentName, '_', letter];
%                         % Append the data
%                         combNames{end+1,1} = combinedStr;
%                         col2(end+1,1) = num2;
%                         col3(end+1,1) = num3;
%                     end
%                     i = i + 1;
%                 end
% 
%                 % Check for duplicates in combNames.
%                 % For duplicate entries, keep the one with the larger third column value.
%                 uniqueNames = unique(combNames, 'stable');
%                 finalNames = cell(length(uniqueNames),1);
%                 finalCol2 = zeros(length(uniqueNames),1);
%                 finalCol3 = zeros(length(uniqueNames),1);
%                 for j = 1:length(uniqueNames)
%                     % Find indices corresponding to the current unique identifier
%                     idx = find(strcmp(combNames, uniqueNames{j}));
%                     if length(idx) == 1
%                         finalNames{j,1} = uniqueNames{j};
%                         finalCol2(j,1) = col2(idx);
%                         finalCol3(j,1) = col3(idx);
%                     else
%                         % More than one occurrence: pick the one with the maximum third column value.
%                         [~, maxIdxLocal] = max(col3(idx));
%                         bestIdx = idx(maxIdxLocal);
%                         finalNames{j,1} = uniqueNames{j};
%                         finalCol2(j,1) = col2(bestIdx);
%                         finalCol3(j,1) = col3(bestIdx);
%                     end
%                 end
% 
%                 % Save the block in the cell array:
%                 % Each block is structured as { otherInteger, combinedIdentifiers, col2, col3 }
%                 bidx = bidx + 1;
%                 blocks{bidx} = {otherInt, finalNames, finalCol2, finalCol3};
%             else
%                 i = i + 1;
%             end
%         else
%             i = i + 1;
%         end
%     else
%         i = i + 1;
%     end
% end
