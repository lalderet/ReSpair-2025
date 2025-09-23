function shortendtcc(infile, outfile, m, maxBatchLines)
% FILTER_DT_FILE  Stream/filter a huge dt-style file without loading it all to RAM.
% Keeps only blocks with > m data lines. Writes in ~maxBatchLines-sized batches.

    if nargin < 3 || isempty(m), m = 4; end
    if nargin < 4 || isempty(maxBatchLines), maxBatchLines = 1000; end

    
    %Example:Shortendtcc_test('inputs_2/dt.cc', 'inputs_2/dt_TEST.cc', 4, 1000)
    %Run the above example to shorten your file so that there are only quality (more than 4 lines) chunks of blocks
    % Ensure output folder exists
    [outDir,~,~] = fileparts(outfile);
    if ~isempty(outDir) && ~exist(outDir,'dir')
        mkdir(outDir);
    end

    % Open files (streamed; nothing loaded yet)
    fin  = fopen(infile, 'r');
    if fin < 0, error('Cannot open %s for reading.', infile); end
    fout = fopen(outfile, 'w');   % use 'a' to append instead of overwrite
    if fout < 0
        fclose(fin);
        error('Cannot open %s for writing.', outfile);
    end

    % Bounded buffers
    batch = {};          % accumulated kept lines to write
    batchCount = 0;      % number of lines currently in batch
    block = {};          % current block: {header; data...}
    haveBlock = false;   % whether we're inside a block yet

    % Stream through the file
    tline = fgetl(fin);
    while ischar(tline)
        if startsWith(strtrim(tline), '#')   % header => process previous block
            if haveBlock   
                if numel(block) - 1 > m
                    % If adding would exceed batch cap, flush first
                    if batchCount + numel(block) > maxBatchLines
                        writeBatch(fout, batch);
                        batch = {}; batchCount = 0;
                    end
                    batch = [batch; block];           %#ok<AGROW>
                    batchCount = batchCount + numel(block);
                end
            end
            block = {tline};    % start new block
            haveBlock = true;
        else
            if haveBlock
                block{end+1,1} = tline;   % add data line to current block
            else
                % Lines before the first header are ignored
            end
        end
        tline = fgetl(fin);
    end

    % Handle last block at EOF
    if haveBlock && (numel(block) - 1 > m)
        if batchCount + numel(block) > maxBatchLines
            writeBatch(fout, batch);
            batch = {}; batchCount = 0;
        end
        batch = [batch; block];
        batchCount = batchCount + numel(block);
    end

    % Final flush
    if ~isempty(batch)
        writeBatch(fout, batch);
    end

    fclose(fin);
    fclose(fout);
    fprintf('Filtered file written to %s\n', outfile);
end

function writeBatch(fout, lines)
    % Helper: write a cell array of lines to file
    for k = 1:numel(lines)
        fprintf(fout, '%s\n', lines{k});
    end
end

%Keeps the same number of shortened events as the high memory version 
%Does not skip data 
%Matlab memory usage dormant: 
%matlab memory usage with high memory version:
%matlab memroy usage with low memory version: 
