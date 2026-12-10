function [gene_struct_table,IndexTable] = A4_GenerateGeneTableIndex(settings,gene_table)
BitScore_Function = @(L,K,S0) (L*S0-log(K))/log(2);
subh = @(x,k) x(k,:);
if ~isfield(settings,'GeneTableIndexGenerationParameters')
    settings.GeneTableIndexGenerationParameters = NoFieldDefaultParameterValue('GeneTableIndexGenerationParameters');
end
if ~isfield(settings,'clusterProfile')
    settings.clusterProfile = NoFieldDefaultParameterValue('clusterProfile');
end
if ~isfield(settings,'parquetReadSize')
    settings.parquetReadSize = NoFieldDefaultParameterValue('parquetReadSize');
end
TranscriptName = settings.GeneName;
minHomologySize = settings.MinHomologySearchTargetSize;
maxExpectValue = settings.MaxExpectValue;
minBitScore = settings.MinBitScore;
clusterProfile = settings.clusterProfile;
selectedVariables = settings.GeneTableIndexGenerationParameters.selectedVariables;
storedVariableNames = settings.GeneTableIndexGenerationParameters.storedVariableNames;
storedVariableTypes = settings.GeneTableIndexGenerationParameters.storedVariableTypes;
parquetReadSize = settings.parquetReadSize;
[Lambda, Kappa] = Lookup_blastn_ScoreParameters(settings);
index_Mat = fullfile(settings.FolderRootName,['(' TranscriptName ')_' settings.rootName '_filtered_gene_hit_index_table' settings.designerName '.mat']);
index_struct_Mat = fullfile(settings.FolderRootName,['(' TranscriptName ')_' settings.rootName '_filtered_gene_hit_index_struct' settings.designerName '.mat']);
gene_Mat = fullfile(settings.FolderRootName,['(' TranscriptName ')_' settings.rootName '_filtered_gene_table' settings.designerName '.mat']);
gene_struct_Mat = fullfile(settings.FolderRootName,['(' TranscriptName ')_' settings.rootName '_filtered_gene_struct' settings.designerName '.mat']);
isIndexValidA = false;
isIndexValidB = false;
isIndexValidC = false;
isIndexValidD = false;
if (isfile(index_Mat))
    d = dir(index_Mat);
    if (d.bytes>0)
        isIndexValidA = true;
    end
end
if (isfile(index_struct_Mat))
    d = dir(index_struct_Mat);
    if (d.bytes>0)
        isIndexValidB = true;
    end
end
if (isfile(gene_Mat))
    d = dir(gene_Mat);
    if (d.bytes>0)
        isIndexValidC = true;
    end
end
if (isfile(gene_struct_Mat))
    d = dir(gene_struct_Mat);
    if (d.bytes>0)
        isIndexValidD = true;
    end
end
isIndexValid = (isIndexValidA&isIndexValidB&isIndexValidC&isIndexValidD==true);
isGeneTableEmpty = isempty(gene_table);
if (~isIndexValid)
    if (~isGeneTableEmpty)
        gene_table = sortrows(gene_table,[7 6],'ascend');
        gene_table = gene_table(gene_table.Match>=minHomologySize,:);
        gene_table = gene_table(gene_table.Expect<=maxExpectValue,:);
        gene_table = gene_table(BitScore_Function(Lambda,Kappa,gene_table.Score)>=minBitScore);
        MinusStrandedHits = find(contains(gene_table.Strand,'Minus'));
        gene_table_NamesZ = convertCharsToStrings(gene_table.Name);
        contains_RNA = find(ismember(gene_table_NamesZ,settings.RNAdbParser));
        RNA_MissedFilteredHits = intersect(MinusStrandedHits,contains_RNA);clear contains_RNA
        gene_table = gene_table(setdiff(1:size(gene_table,1),RNA_MissedFilteredHits),:);
        gene_table.Ax = min(gene_table.SubjectIndices,[],2);
        gene_table.Bx = max(gene_table.SubjectIndices,[],2);
        gene_table = sortrows(gene_table,[7 13],'ascend');
        if (~isfile(index_Mat) || ~isfile(index_struct_Mat))
            IndexTable = gene_table(:,{'Name','Match','Ax','Bx','ProbeNum','Score','Expect'});
            IndexTable = sortrows(IndexTable, {'Match','ProbeNum'});
            IndexTable = sortrows(IndexTable, {'Match','Ax'});
            IndexTable.StrandNum = double(~contains(gene_table.Strand,'Minus'));
            IndexTable.QueryStart = gene_table.QueryIndices(:,1);
            IndexTable.QueryEnd   = gene_table.QueryIndices(:,2);
            [~, ~, NameIdentifier] = unique(IndexTable.Name);
            IndexTable.NameIdentifier = uint32(NameIdentifier);
            GlobalRows = (1:height(IndexTable))';
            rowNumbers = uint32(GlobalRows);
            IndexTable.RowID = rowNumbers;
            S1 = table2struct(IndexTable,'ToScalar',true);
            save(index_Mat,'-mat','IndexTable','-v7.3');
            save(index_struct_Mat,'-mat','-struct','S1','-v7.3');clear S1
        else
            load(index_Mat,'IndexTable');
        end
        if (~isfile(gene_Mat) || ~isfile(gene_struct_Mat))
            Alignment_Cell = gene_table.Alignment;
            gene_struct_table = table('Size',[height(IndexTable) numel(storedVariableNames)],'VariableTypes',storedVariableTypes,'VariableNames',storedVariableNames);
            gene_struct_table(:,selectedVariables(~ismember(selectedVariables,'Alignment'))) = gene_table(:,selectedVariables(~ismember(selectedVariables,'Alignment')));
            gene_struct_table.('TargetAlignment')(:) = cellfun(@(x) x(3,:),Alignment_Cell,'UniformOutput',false);
            gene_struct_table.('ProbeAlignment')(:) = cellfun(@(x) x(1,:),Alignment_Cell,'UniformOutput',false);
            clear Alignment_Cell
            save(gene_Mat,'-mat','gene_struct_table','-v7.3');
            S = table2struct(gene_struct_table,'ToScalar',true);
            save(gene_struct_Mat,'-mat','-struct','S','-v7.3');clear S
        else
            load(gene_Mat,'gene_struct_table');
        end
    else
        RNAdbParser = settings.RNAdbParser;
        gene_table_FileDataStoreFolder = fullfile(settings.FolderRootName,['(' settings.GeneName ')_' settings.rootName '_' settings.designerName '_gene_hit_table_FileDataStore']);
        if exist(gene_table_FileDataStoreFolder,'dir')
            pool = gcp('nocreate');
            if ~isempty(pool)
                % Cancel all background evaluations
                cancelAll(pool.FevalQueue);
                % If you strictly must tear down the pool:
                delete(pool);
            end
            if (settings.clusterStatus)
                pc = parcluster(clusterProfile);
                cpus = getenv('SLURM_JOB_CPUS_PER_NODE');
                if isempty(cpus)% Fallback if not running inside a SLURM job
                    parpool(pc);
                else
                    parpool(pc, str2double(cpus));
                end
            else
                parpool('local', settings.num_parpool_local);
            end
            spmd
                warning('off','all')
            end
            if (~isfile(index_Mat) || ~isfile(index_struct_Mat))
                ds = parquetDatastore(gene_table_FileDataStoreFolder);
                ds.Files = sort(ds.Files);
                pds_files = sort(string(ds.Files));
                IndexParts = cell(1,numel(pds_files));
                fprintf("generating blast table index file")
                fprintf('\n')
                fprintf('\n')
                wb = parwaitbar(numel(pds_files),'WaitMessage', 'Converting');
                parfor FileID = 1:numel(pds_files)
                    pause(0.1)
                    PartTable = [];
                    pds = parquetDatastore(pds_files(FileID));
                    pds.ReadSize = parquetReadSize;
                    PartID = uint32(0);
                    FileRowOffset = uint64(0);
                    RowGroupOffset = uint32(0);
                    previousRowGroup = 1;
                    while hasdata(pds)
                        PartID = PartID + uint32(1);
                        [T,info] = read(pds);
                        nOriginal = height(T);
                        currentRowGroup = info.RowGroups;
                        RowInFile = FileRowOffset + uint64((1:nOriginal)');
                        RowInPart = uint32((1:nOriginal)');
                        if (strcmp(pds.ReadSize,'rowgroup'))
                            RowInRowGroup = uint32((1:nOriginal)');
                        else
                            RowInRowGroup = RowGroupOffset + uint32((1:nOriginal)');
                        end
                        FileRowOffset = FileRowOffset + uint64(nOriginal);
                        if (currentRowGroup~=previousRowGroup)
                            RowGroupOffset = RowGroupOffset + uint32(nOriginal);
                        else
                            RowGroupOffset = uint32(0);
                        end
                        keep = T.Match >= minHomologySize;
                        keep = keep & (T.Expect<=maxExpectValue);
                        keep = keep & (BitScore_Function(Lambda,Kappa,T.Score)>=minBitScore);
                        keep = keep & ~(contains(T.Strand,'Minus') & ismember(T.Name,RNAdbParser));
                        T = T(keep,:);
                        previousRowGroup = currentRowGroup;
                        RowInFile = RowInFile(keep);
                        RowInPart = RowInPart(keep);
                        RowInRowGroup = RowInRowGroup(keep);
                        T.Ax = min([T.SubjectStart,T.SubjectEnd],[],2);
                        T.Bx = max([T.SubjectStart,T.SubjectEnd],[],2);
                        PartTable = [PartTable;table(...
                            PartID+zeros(size(RowInPart,1),1,'uint32'),...
                            RowInPart,...
                            uint16(FileID)+zeros(size(RowInPart,1),1,'uint16'),...
                            RowInFile,...
                            uint16(info.RowGroups)+zeros(size(RowInPart,1),1,'uint16'),...
                            RowInRowGroup,...
                            T.Name,...
                            T.Match,...
                            T.Ax,...
                            T.Bx,...
                            T.QueryStart,...
                            T.QueryEnd,...
                            T.ProbeNum,...
                            double(~contains(T.Strand,'Minus')),...
                            T.Score,...
                            T.Expect,...
                            'VariableNames',{'PartID','RowInPart','FileID','RowInFile','RowGroupID','RowInRowGroup','Name','Match','Ax','Bx','QueryStart','QueryEnd','ProbeNum','StrandNum','Score','Expect'})];
                    end
                    IndexParts{FileID} = PartTable;
                    progress(wb);
                end
                wb.delete();clear PartTable
                IndexTable = vertcat(IndexParts{:});clear IndexParts
                IndexTable = sortrows(IndexTable, {'Match','ProbeNum'});
                IndexTable = sortrows(IndexTable, {'Match','Ax'});
                GlobalRows = (1:height(IndexTable))';
                rowNumbers = uint32(GlobalRows);
                IndexTable.RowID = rowNumbers;
                [~, ~, NameIdentifier] = unique(IndexTable.Name);
                IndexTable.NameIdentifier = uint32(NameIdentifier);
                S1 = table2struct(IndexTable,'ToScalar',true);
                save(index_Mat,'-mat','IndexTable','-v7.3');
                save(index_struct_Mat,'-mat','-struct','S1','-v7.3');clear S1
            else
                load(index_Mat,'IndexTable');
            end
            numberOfRowGroups = max(IndexTable.RowGroupID);
            if (~isfile(gene_Mat) || ~isfile(gene_struct_Mat))
                gene_struct_table = table('Size',[height(IndexTable) numel(storedVariableNames)],'VariableTypes',storedVariableTypes,'VariableNames',storedVariableNames);
                fprintf("getting sequences using blast table index file")
                fprintf('\n')
                fprintf('\n')
                wb = parwaitbar(numel(pds_files),'WaitMessage', 'Converting');
                for FileID = 1:numel(pds_files)
                    for rowGroupID = 1:numberOfRowGroups
                        idx = IndexTable.FileID == FileID & IndexTable.RowGroupID == rowGroupID;
                        if ~any(idx)
                            continue
                        end
                        wantedRows = IndexTable.RowInRowGroup(idx);
                        globalRows = find(idx);
                        T = parquetread(pds_files(FileID),'SelectedVariableNames',selectedVariables,'RowGroups',rowGroupID);
                        gene_struct_table(globalRows,selectedVariables(~ismember(selectedVariables,'Alignment'))) = T(wantedRows,selectedVariables(~ismember(selectedVariables,'Alignment')));
                        if (ismember('Alignment',selectedVariables))
                            gene_struct_table.('TargetAlignment')(globalRows) = arrayfun(@(x) subh(char(splitlines(x)),3), T.Alignment(wantedRows),'Un',0);
                            gene_struct_table.('ProbeAlignment')(globalRows) = arrayfun(@(x) subh(char(splitlines(x)),1), T.Alignment(wantedRows),'Un',0);
                        end
                    end
                    wb.progress();
                end
                wb.delete();
                save(gene_Mat,'-mat','gene_struct_table','-v7.3');
                S = table2struct(gene_struct_table,'ToScalar',true);
                save(gene_struct_Mat,'-mat','-struct','S','-v7.3');clear S
            else
                load(gene_Mat,'gene_struct_table');
            end
        end
    end
else
    load(gene_Mat,'gene_struct_table');
    load(index_Mat,'IndexTable');
end
ProbeDesignBookmarkFile = fullfile(settings.FolderRootName,[settings.FolderName settings.designerName '_bookmark.json']);
if (~isfile(ProbeDesignBookmarkFile))
    fprintf("Bookmark File not found checking if TrueProbes should uses full or datastores")
    fprintf('\n')
    fprintf('\n')
    bookmarkState = struct();
    bookmarkState.LastUpdated = datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss');
    bookmarkState.ProcessedSteps = {};
    bookmarkState.BLASTING.useDatastore = false;
    bookmarkState.BLASTING.useFullMemory = false;
    bookmarkState.BLASTING.isComplete = false;
    if (~isempty(gene_table))
        bookmarkState.BLASTING.useFullMemory = true;
        bookmarkState.BLASTING.isComplete = true;
    else
        gene_table_FileDataStoreFolder = fullfile(settings.FolderRootName, ['(' TranscriptName ')_' settings.rootName '_' settings.designerName '_gene_hit_table_FileDataStore']);
        if exist(gene_table_FileDataStoreFolder,'dir')
            bookmarkState.BLASTING.useDatastore = true;
            bookmarkState.BLASTING.isComplete = true;
        end
    end
else % 1. Read and decode bookmark state
    bookmarkState_JSON = fileread(ProbeDesignBookmarkFile);
    bookmarkState = jsondecode(bookmarkState_JSON);
end
if (~ismember('FilteredGeneTable_complete',bookmarkState.ProcessedSteps))
    bookmarkState.ProcessedSteps = [bookmarkState.ProcessedSteps; {'FilteredGeneTable_complete'}];
end
bookmarkState.FilteredGeneTable.isComplete = true;
updatedJSON = jsonencode(bookmarkState, 'PrettyPrint', true);
fid = fopen(ProbeDesignBookmarkFile, 'w');
fprintf(fid, '%s', updatedJSON);
fclose(fid);
end